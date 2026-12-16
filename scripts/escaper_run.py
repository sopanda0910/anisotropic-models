"""Smooth bound-unbound transition (gcdf/escapers.py) on M4: fake-cluster gates, then the real cluster. Criteria: PLAN.md 2026-12-14
"escaper tail". Usage: PYTHONPATH=. .venv/Scripts/python scripts/escaper_run.py mocks --truths none,badfield,esc --n 5 | real --gates-passed
"""

import os
import sys
import json
import time
import copy
import argparse
import numpy as np
from scipy.optimize import minimize

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
from gcdf import likelihood as LK  # noqa: E402
from gcdf.escapers import Escaper  # noqa: E402
from gcdf.freeform import FreeForm, Fit  # noqa: E402
from freeform_run import load, rings_TR, count_chi2, checks  # noqa: E402

ES = np.array([1.25, 1.5, 2, 2.5, 3, 4, 5, 6])  # mas/yr, field window; R > 20'


def field_extra(data, Rmin=20.0):
    """(amount relative to the field model, sigma, dlnL) of one more field Gaussian on the cluster's motion"""
    s = data.sets["gaia"]
    f = s["field"]
    r = s["R"] > Rmin
    n = np.histogram(np.hypot(*s["u"][r].T), ES)[0]
    x = np.random.default_rng(1).standard_normal((2000000, 2))
    P = []
    for m, T in zip(f["m"], f["T"]):
        P.append(np.histogram(np.hypot(*(m + x @ np.linalg.cholesky(T).T).T), ES)[0] / len(x))
    base = r.sum() * f["W"][r].mean(0) @ np.array(P)
    ex = lambda p: r.sum() * np.exp(p[0]) * -np.diff(np.exp(-0.5 * ES**2 / np.exp(2 * p[1])))
    nll = lambda p: np.sum(base + ex(p) - n * np.log(base + ex(p)))
    q = min(
        (
            minimize(nll, [a, b], method="Nelder-Mead", bounds=[(-14, -2), (np.log(0.7), np.log(6))])
            for a in (-7, -5)
            for b in (0.3, 1.0)
        ),
        key=lambda z: z.fun,
    )
    print("field window: seen", n, "model", base.round(1), "corrected", (base + ex(q.x)).round(1), flush=True)
    return float(np.exp(q.x[0])), float(np.exp(q.x[1])), float(nll([-30, 0.0]) - q.fun)


def set_field(data, eps, sig, replace=False):
    """data with the extra field component (relative amount eps); replace: change the amount of the one already there"""
    out = copy.copy(data)
    out.sets = dict(data.sets)
    s = dict(data.sets["gaia"])
    f = dict(s["field"])
    if replace:
        f["W"] = f["W"][:, :-1] / (1 - f["W"][:, -1:])
    else:
        f["m"] = np.vstack([f["m"], [0.0, 0.0]])
        f["T"] = np.concatenate([f["T"], sig**2 * np.eye(2)[None]])
    f["W"] = np.c_[f["W"], np.full(len(f["W"]), eps)] / (1 + eps)
    s["field"] = f
    out.sets["gaia"] = s
    return out


HOLES = ((49.0, 30.1, 8.0),)  # arcmin (x, y, radius): NGC 6144, 57.5' from M4 (PLAN.md 2026-12-16)


def _outside(x, y, holes):
    return np.all([np.hypot(x - a, y - b) > r for a, b, r in holes], axis=0)


def set_mask(data, holes=HOLES):
    """cut circles out of the Gaia field: their stars, and their area in the counts and in the uneven-background fit"""
    out = copy.copy(data)
    out.sets = dict(data.sets)
    s = dict(data.sets["gaia"])
    n = len(s["R"])
    ok = _outside(s["R"] * np.cos(s["theta"]), s["R"] * np.sin(s["theta"]), holes)
    for k, v in list(s.items()):
        if isinstance(v, np.ndarray) and v.shape[:1] == (n,):
            s[k] = v[ok]
    s["field"] = dict(s["field"], W=s["field"]["W"][ok])
    t = (np.arange(7200) + 0.5) * 2 * np.pi / 7200
    R = np.linspace(0, 61, 1221)
    s["pos"] = dict(
        s["pos"],
        holes=holes,
        open=(R, np.array([_outside(q * np.cos(t), q * np.sin(t), holes).mean() for q in R])),
    )
    out.sets["gaia"] = s
    print(f"mask: {n - ok.sum()} of {n} Gaia stars cut", flush=True)
    return out


def _poly(x, y, n):
    """Monomials (x/60)^i (y/60)^j with 0 < i + j <= n, for x and y in arcmin."""
    return (
        np.stack(
            [(x / 60) ** i * (y / 60) ** j for i in range(n + 1) for j in range(n + 1 - i) if i + j > 0], 1
        )
        if n
        else np.zeros((len(x), 0))
    )


def measure_h(data, orders=(0, 1, 2, 3, 4, 5, 6, 8), umin=3.0, nfold=5, verbose=True):
    """uneven background: ln h = polynomial in (x, y), Poisson fit to the stars faster than umin, order by cross-validation.
    Returns (h at every Gaia star, (R, azimuthal mean of h))"""
    s = data.sets["gaia"]
    pos = s["pos"]
    z = np.hypot(*s["u"].T) > umin
    r, w = np.polynomial.legendre.leggauss(60)
    r = np.sqrt(0.5 * (r + 1) * (pos["Rmax"] ** 2 - pos["Rmin"] ** 2) + pos["Rmin"] ** 2)  # equal areas
    t = np.arange(96) * 2 * np.pi / 96
    holes = pos.get("holes", ())
    c0 = {k: v for k, v in pos.items() if k != "open"}
    a = (w[:, None] * LK._completeness_at(c0, r)[:, None] * np.ones(96)).ravel()
    gx, gy = (r[:, None] * np.cos(t)).ravel(), (r[:, None] * np.sin(t)).ravel()
    if holes:
        a = a * _outside(gx, gy, holes)
    a /= a.sum()
    x, y = s["R"] * np.cos(s["theta"]), s["R"] * np.sin(s["theta"])
    fold = np.random.default_rng(5).integers(0, nfold, len(x))

    def fit(n, m):
        """Polynomial (order n) for ln h, fitted to the field stars m by Newton steps; returns coefficients and normalisation."""
        B, Q = _poly(x[m], y[m], n).sum(0), _poly(gx, gy, n)
        N = m.sum()
        c = np.zeros(Q.shape[1])
        for _ in range(60):  # Newton; ln L = sum ln h - N ln(int c h)
            p = a * np.exp(Q @ c)
            p /= p.sum()
            g = B - N * (p @ Q)
            H = N * ((Q.T * p) @ Q - np.outer(p @ Q, p @ Q))
            st = np.linalg.solve(H + 1e-6 * N * np.eye(len(c)), g - 1e-6 * N * c) if len(c) else c
            c = c + st * min(1, 1 / max(np.abs(Q @ st).max(), 1e-9)) if len(c) else c
            if not len(c) or np.abs(Q @ st).max() < 1e-6:
                break
        return c, -np.log(a @ np.exp(Q @ c))

    cv = []
    for n in orders:
        v = 0.0
        for f in range(nfold):
            c, k = fit(n, z & (fold != f))
            m = z & (fold == f)
            v += np.sum(_poly(x[m], y[m], n) @ c + k)
        cv.append(v)
    n = orders[int(np.argmax(cv))]
    c, k = fit(n, z)
    R = np.r_[0.0, np.geomspace(0.5, 61, 80)]
    ring = lambda q: _outside(q * np.cos(t), q * np.sin(t), holes) if holes else np.ones(len(t), bool)
    hb = np.array([np.mean(np.exp(_poly(q * np.cos(t), q * np.sin(t), n) @ c + k)[ring(q)]) for q in R])
    if verbose:
        print(
            "uneven background: held-out gain by order",
            dict(zip(orders, np.round(np.array(cv) - cv[0], 1).tolist())),
            "-> order",
            n,
            "| mean h at 5, 15, 26, 42, 53':",
            np.interp([5, 15, 26, 42, 53], R, hb).round(3),
            flush=True,
        )
    return np.exp(_poly(x, y, n) @ c + k), (R, hb)


def apply_h(data, h, hbar, stars=True):
    """h enters as a weight on the field density of each star; the area integral is unchanged because h has mean 1"""
    out = copy.copy(data)
    out.sets = dict(data.sets)
    s = dict(data.sets["gaia"])
    s["pos"] = dict(s["pos"], hbar=hbar)
    if stars:
        s["field"] = dict(s["field"], W=s["field"]["W"] * h[:, None])
        s["h"] = h
    out.sets["gaia"] = s
    return out


def strip_h(data):
    """Copy of the data without the stored field profile hbar."""
    out = copy.copy(data)
    out.sets = dict(data.sets)
    s = dict(data.sets["gaia"])
    s["pos"] = {k: v for k, v in s["pos"].items() if k != "hbar"}
    out.sets["gaia"] = s
    return out


# parameters: W0, g, ln r0, ln v0, ln d | ln q, ln eta
LO, HI = np.array([1.5, 0.5, -0.5, 0.5, 0.3, -13.0, np.log(0.15)]), np.array(
    [9.5, 3.2, 3.0, 2.5, 0.9, 0.0, 0.0]
)
STEP = np.array([0.1, 0.08, 0.03, 0.01, 0.01, 0.3, 0.1])


def model_at(p):
    return Escaper(p[0], p[1], *((np.exp(p[5]), np.exp(p[6])) if len(p) > 5 else ()))


def scales(p, best):
    return dict(best, r0=float(np.exp(p[2])), v0=float(np.exp(p[3])), d=float(np.exp(p[4])))


def stage1(data, best, x0s, P, itmax=25):
    """isotropic parametric fit, all shape and scale parameters together: Gauss-Newton with the information matrix taken from
    the per-star scores (BHHH, finite differences), damped. Returns (lnL incl. distance prior, p, n evaluations, lnL of all starts)
    """
    sd = LK.d_prior_sd(P)
    cnt = [0]

    def ev(p):
        """(ln L with the distance prior, ln L of each star) for parameters p; -1e9 outside the limits or if no model exists."""
        n = len(p)
        cnt[0] += 1
        if np.any(p < LO[:n] - 1e-9) or np.any(p > HI[:n] + 1e-9):
            return -1e9, None
        try:
            b = scales(p, best)
            F = Fit(FreeForm(model_at(p), nE=2, kap=(0.0, 1.0)), data, b)
            r = F.fit_ref()
            return r["lnL"] - 0.5 * ((b["d"] - P["D"]) / sd) ** 2, per_star(F, r["x"])
        except (ValueError, IndexError, FloatingPointError):
            return -1e9, None

    res = []
    for x0 in x0s:
        x = np.array(x0, float)
        n = len(x)
        f, l = ev(x)
        mu, small = 1e-3, 0
        for it in range(itmax):
            G = []
            for k in range(n):
                h = 0.25 * STEP[k]
                y = x.copy()
                y[k] += h if x[k] + h < HI[k] else -h
                fk, lk = ev(y)
                if lk is None:
                    y = 2 * x - y
                    fk, lk = ev(y)
                G.append(
                    ((lk - l) if lk is not None else 0 * l, (fk - f) if lk is not None else 0.0, y[k] - x[k])
                )
            g = np.array([a[1] / a[2] for a in G])
            S = np.array([a[0] / a[2] for a in G])
            S -= S.mean(1, keepdims=True)
            J = S @ S.T
            J[4, 4] += (np.exp(x[4]) / sd) ** 2
            fix = ((x >= HI[:n] - 1e-6) & (g > 0)) | ((x <= LO[:n] + 1e-6) & (g < 0))
            ok = ~fix
            gain = 0.0
            for _ in range(7):
                A = J[np.ix_(ok, ok)]
                st = np.zeros(n)
                st[ok] = np.linalg.solve(
                    A + np.diag(mu * np.diag(A) + 1e-9 + 1e-3 / STEP[:n][ok] ** 2), g[ok]
                )
                st *= min(1.0, 1.0 / np.max(np.abs(st) / (8 * STEP[:n])))
                y = np.clip(x + st, LO[:n], HI[:n])
                fy, ly = ev(y)
                if fy > f:
                    gain = fy - f
                    x, f, l = y, fy, ly
                    mu = max(mu / 5, 1e-5)
                    break
                mu = mu * 8 + 1e-3
            small = small + 1 if gain < 0.05 else 0
            if gain == 0.0 or small >= 2:
                break
        res.append((f, x))
    res.sort(key=lambda z: -z[0])
    return res[0][0], res[0][1], cnt[0], [round(float(z[0]), 1) for z in res]


def per_star(F, x):
    """per-star ln L (the Poisson term shared equally among the Gaia stars)"""
    K = F.ff.K
    w, nf, p, out = np.exp(x[:K]), np.exp(x[K]), K + 1, []
    for d in F.D.values():
        a = d["A"] @ w
        if "G" in d:
            out.append(np.log(a + nf * d["b"] + 1e-300) - (d["G"] @ w + nf * d["H"]) / len(a))
        else:
            e = 1 / (1 + np.exp(-x[p : p + d["nc"]]))[d["cell"]]
            p += d["nc"]
            out.append(
                np.log(
                    e * ((1 - d["fo"]) * a / (d["S"] @ w + 1e-300) + (d["fo"] * d["po"] if d["fo"] else 0))
                    + (1 - e) * d["b"]
                    + 1e-300
                )
            )
    return np.concatenate(out)


def analyse(data, best, P, x0, lam=None, tails=((-3.0, np.log(0.45)), (-0.7, np.log(0.35)))):
    """Fit without (A) and with (B) the unbound tail, isotropic first and then free-form; returns gains and parameters."""
    t0 = time.time()
    r, keep = {}, {}
    for br in "AB":
        st = (
            [x0]
            if br == "A"
            else [np.r_[r["A"]["p"], t] for t in tails]
            + [
                np.r_[4.8, 1.3, np.log(3.3), r["A"]["p"][3:5], -5.0, np.log(0.45)],
                np.r_[r["A"]["p"], -12.0, np.log(0.45)],
            ]
        )  # last: no tail (nested)
        L, p, n, allr = stage1(data, best, st, P)
        m, b = model_at(p), scales(p, best)
        F = Fit(FreeForm(m), data, b)
        ref = F.fit_ref()
        if lam is None:
            from freeform_run import LAMS

            cv = F.cv(LAMS).sum(1)
            lam = LAMS[int(np.argmax(cv[:-1]))]
        f = F.fit(*lam)
        keep[br] = (m, b, F, ref, f)
        dp = -0.5 * ((b["d"] - P["D"]) / LK.d_prior_sd(P)) ** 2
        r[br] = dict(
            p=p.tolist(),
            lnL1=L,
            starts=allr,
            nev=n,
            r_crit=m.r_crit * b["r0"],
            f_pe1=F.ff.unbound(ref["w"]),
            lam=list(lam),
            obj2=f["obj"] + dp,
            lnL2=f["lnL"] + dp,
            ok=f["ok"],
            f_pe2=F.ff.unbound(f["w"]),
            TR=rings_TR(F.ff.table(f["w"]), b, data).tolist(),
            chi2_1=count_chi2(F, ref["x"]),
            chi2_2=count_chi2(F, f["x"]),
        )
    for k, i in (("1", 3), ("2", 4)):
        d = per_star(keep["B"][2], keep["B"][i]["x"]) - per_star(keep["A"][2], keep["A"][i]["x"])
        r["se" + k] = float(d.std() * np.sqrt(len(d)))
    r.update(
        gain1=r["B"]["lnL1"] - r["A"]["lnL1"], gain2=r["B"]["obj2"] - r["A"]["obj2"], seconds=time.time() - t0
    )
    return r, keep


def show(tag, r):
    """Print the gains of the tail and the parameters of both fits."""
    print(
        f"{tag}: gain of the tail: stage 1 {r['gain1']:.1f} (SE {r['se1']:.1f}), stage 2 {r['gain2']:.1f} (SE {r['se2']:.1f})  {r['seconds']:.0f} s"
    )
    for b in "AB":
        q = r[b]
        p = q["p"]
        print(
            f"   {b}: W0 {p[0]:.2f} g {p[1]:.2f} r0 {np.exp(p[2]):.2f}' v0 {np.exp(p[3]):.2f} d {np.exp(p[4]):.3f}"
            + (f" q {np.exp(p[5]):.2g} eta {np.exp(p[6]):.2f}" if len(p) > 5 else "")
            + f" | r_crit {q['r_crit']:.1f}' unbound {100*q['f_pe1']:.2f}% -> {100*q['f_pe2']:.2f}% | count chi2 {q['chi2_1']:.0f} -> {q['chi2_2']:.0f} | T/R "
            + " ".join(f"{x:.3f}" for x in q["TR"])
            + f" | lam {q['lam']} starts {q['starts']}",
            flush=True,
        )


def truth(kind, best):
    """Parameters of the fake clusters: King, or an escaper model with 2.5% unbound stars for kind = "esc"."""
    if kind != "esc":
        return np.r_[4.5, 2.25, np.log([best["r0"], best["v0"], best["d"]])]
    q = lambda lq: Escaper(5.0, 1.2, np.exp(lq), 0.5)
    lq = np.linspace(-7, -1, 25)
    lq = float(np.interp(0.025, [q(x).f_pe for x in lq], lq))
    m = q(lq)
    return np.r_[5.0, 1.2, np.log([42.0 / m.r_crit, best["v0"], best["d"]]), lq, np.log(0.5)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("mocks", "real"))
    ap.add_argument("--n", type=int, default=5)
    ap.add_argument("--truths", default="none,badfield,esc")
    ap.add_argument("--gates-passed", action="store_true")
    ap.add_argument("--seed", type=int, default=300)
    ap.add_argument(
        "--uneven", action="store_true", help="background shape measured from the certain non-members"
    )
    ap.add_argument("--mask", action="store_true", help="cut out NGC 6144")
    a = ap.parse_args()
    _, data, best = load()
    P = data.params
    out = {}
    if a.mask:
        data = set_mask(data)
    eps, sig, dl = field_extra(data)
    print(
        f"extra field component: {100*eps:.3f}% of the field, sigma {sig:.2f} mas/yr, gain {dl:.1f} in its window",
        flush=True,
    )
    data = set_field(data, eps, sig)
    x0 = truth("none", best)
    tag = ("_uneven" if a.uneven else "") + ("_mask" if a.mask else "")
    if a.uneven:
        h, hbar = measure_h(data)
        data = apply_h(
            data, h, hbar, stars=a.stage == "real"
        )  # mocks: only the radial law, for drawing (angles are borrowed from real stars)
    if a.stage == "mocks":
        mb = dict(best, s_los_g4=None, f_out_los=0.0, s_los=1.5)
        err = {k: v for k, v in mb.items() if k in LK.ERR_KEYS and k != "c_gaia"}
        mb["c_gaia"] = 0.0
        for tr in a.truths.split(","):
            p = truth(tr, best)
            m, b = model_at(p), scales(p, mb)
            ff = FreeForm(m, n=50, nR=100)
            gen = set_field(data, 2 * eps, sig, True) if tr == "badfield" else data
            w = np.ones(ff.K)
            T = ff.table(w)
            fr = Fit(ff, data, b).fit_ref()
            N, nf = fr["w"][0], np.exp(fr["x"][ff.K])
            print(
                f"truth {tr}: r_crit {m.r_crit*b['r0']:.1f}' unbound {100*ff.unbound(w):.2f}%  N {N:.0f} field {nf:.3f}",
                flush=True,
            )
            out[tr] = []
            for s in range(a.n):
                mk, _, _ = LK.mock_positions(T, gen, b["r0"], b["v0"], b["d"], N, nf, err, seed=a.seed + s)
                if tr == "badfield":
                    mk = set_field(mk, eps, sig, True)
                if a.uneven:
                    mk = strip_h(mk)
                    if tr == "none":
                        q, _ = analyse(mk, b, P, x0, lam=(3.0, 3.0))
                        show(f"{tr} {s} FLAT background assumed", q)
                    mk = apply_h(mk, *measure_h(mk))
                r, _ = analyse(mk, b, P, x0, lam=(3.0, 3.0))
                if a.uneven and tr == "none":
                    r["flat"] = q
                r["truth"] = p.tolist()
                r["lnL_truth"] = stage1(mk, b, [p], P, itmax=0)[0]
                print(f"   lnL of B above the truth: {r['B']['lnL1'] - r['lnL_truth']:.1f}")
                out[tr].append(r)
                show(f"{tr} {s}", r)
            json.dump(
                out,
                open(
                    os.path.join(
                        ROOT,
                        f"data/interim/NGC6121_escaper_mocks{tag}_{'_'.join(a.truths.split(','))}_s{a.seed}.json",
                    ),
                    "w",
                ),
            )
    else:
        assert a.gates_passed
        r, keep = analyse(data, best, P, x0)
        show("M4", r)
        out = dict(r, field=[eps, sig, dl])
        for br in "AB":
            m, b, F, ref, f = keep[br]
            print("branch", br, "(free tiles; 'king' = its isotropic parametric model)")
            m.W0 = m.W0
            out["checks" + br] = checks(None, m, F, f, data, b)
        json.dump(out, open(os.path.join(ROOT, f"data/interim/NGC6121_escaper_real{tag}.json"), "w"))
