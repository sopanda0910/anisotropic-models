"""Calibration of the fixed-rho(r) test (PLAN.md 2026-12-16).

Fake clusters are drawn with M4's counts-only density, its best Cuddeford-Louis anisotropy and a black hole of 0, 0.5
or 1% of the stars. Each is refitted in full by the steps used for M4: membership weights, rho(r) from the counts,
anisotropy, black-hole profile. A valid 95% limit must lie above the true mass in 95% of the fakes.

Notation as in fixed_rho.py. S is the Setup object, y = (ln v0, ln d).
Usage: PYTHONPATH=. .venv/Scripts/python -u scripts/fixed_rho_mocks.py check --bh 0.005 --seed 20001 | real
"""

import os, sys, json, time, argparse
import numpy as np
from scipy.optimize import minimize
import fixed_rho as X
from gcdf import likelihood as LK
from gcdf.clcore import CLForm, BoundBase
from gcdf.freeform import Fit
from freeform_run import rings_TR
from escaper_run import model_at, measure_h, apply_h, strip_h
from darkcore_run import limit

# projected half-light radius of M4 [arcmin]
RH = 4.645
# anisotropy of the fake clusters: ra [RH] and alpha
RA, AL = 3.0, -2.0
# grids of the analysis: ra [RH] and black-hole mass / stellar mass
RAS = (1.0, 2.0, 3.0, 5.0)
BH = (0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.02)
# uncertainty of the HST error scale
SD_HST = 0.058
# step scale and limits of the density parameters q
SCALE = np.array([0.15, 0.06, 0.04, 0.3, 0.1])
LO, HI = np.array([1.5, 0.5, -1.5, -13, np.log(0.15)]), np.array([12, 3.2, 3, 0, 0])
# form: anisotropic model at fixed density, optionally with a black hole; mkbase: density parameters q -> BoundBase
form = lambda base, r0, ra, al, mu=0.0, **k: CLForm(base, ((mu, 0.0),) if mu else (), ra * RH / r0, al, **k)
mkbase = lambda q: BoundBase(model_at(np.r_[q[:3], 0, 0, q[3:]]))


class Setup:
    """M4's data, its counts-only density S.q and the fitted reference model from which the fakes are drawn."""
    def __init__(self):
        d, best, p, self.Rh = X.setup()
        self.q = np.array(json.load(open(X.OUT))["q"])
        self.r0 = float(np.exp(self.q[2]))
        self.data, self.best = d, dict(best, r0=self.r0)
        self.P = d.params
        self.base = mkbase(self.q)
        self.ref = form(self.base, self.r0, RA, AL)
        self.fitted = X.profile(self.ref, d, self.best, self.P)

    def draw(self, mu, seed, parts=()):
        """fake cluster: (data, HST count radii). The true HST error scale scatters by its own uncertainty, the analysis keeps the measured value.
        parts: extra dark components (fraction of the stellar mass, Plummer scale in r0) on top of the black hole mu (added 2026-12-17)"""
        rng = np.random.default_rng(seed + 10**6)
        allp = (((mu, 0.0),) if mu else ()) + tuple(parts)
        ff = CLForm(self.base, allp, RA * RH / self.r0, AL) if allp else self.ref
        T = ff.table(np.ones(1))
        d, b = self.data, dict(self.best)
        v, F, f, y, _ = X.profile(ff, d, b, self.P) if allp else self.fitted
        b.update(v0=float(np.exp(y[0])), d=float(np.exp(y[1])))
        e = dict(LK.DEFAULT_ERR, **{k: w for k, w in b.items() if k in LK.ERR_KEYS})
        src = type(d)({k: dict(s) for k, s in strip_h(d).sets.items()}, d.params)
        src.sets["gaia"]["pos"]["hbar"] = d.sets["gaia"]["pos"]["hbar"]
        g, l = src.sets["gaia"], src.sets["los"]
        # give the generator the errors as they really act: crowding factor for Gaia, error scale for LOS
        fac = lambda R: 1 + e["c_gaia"] * np.exp(-R / e["R_gaia"])
        g["C"] = g["C"] * fac(g["R"])[:, None] ** 2
        sl = np.where(l["src"] == "G4", e["s_los"] if e["s_los_g4"] is None else e["s_los_g4"], e["s_los"])
        C0 = l["C"]
        l["C"] = C0 * sl**2
        sh = float(rng.normal(X.S_HST, SD_HST))
        mk, n1, n2 = LK.mock_positions(
            T,
            src,
            self.r0,
            b["v0"],
            b["d"],
            f["w"][0],
            np.exp(f["x"][1]),
            dict(s_gaia=e["s_gaia"], f_gaia=e["f_gaia"], s_hst=sh, s_los=1.0, dv_los=e["dv_los"]),
            seed=seed,
        )
        g, l = mk.sets["gaia"], mk.sets["los"]
        # put the quoted (unscaled) errors back, so that the analysis starts from the same catalogue as for M4
        g["C"] = g["C"] / fac(g["R"])[:, None] ** 2
        assert len(l["C"]) == len(C0)
        l["C"] = C0.copy()
        # LOS outliers (binaries, wrong members)
        bad = rng.random(len(C0)) < e["f_out_los"]
        l["u"][bad] = e["v_out_los"] * rng.standard_normal(bad.sum())
        mk = strip_h(mk)
        mk = apply_h(mk, *measure_h(mk, verbose=False))
        # HST count stars: radii drawn from the projected density inside R_HST
        r = np.geomspace(2e-3, X.R_HST, 4000)
        w = ff.sig(r / self.r0)[:, 0] * r
        cu = np.r_[0, np.cumsum(0.5 * np.diff(r) * (w[1:] + w[:-1]))]
        return mk, np.interp(rng.random(len(self.Rh)) * cu[-1], cu, r), sh


def counts(S, d, Rh):
    """the count likelihood with the membership weights of the reference velocity law, fitted to these data"""
    _, F, f, _, _ = X.profile(S.ref, d, S.best, S.P)
    C = X.Counts.__new__(X.Counts)
    D = F.D["gaia"]
    R = d.sets["gaia"]["R"]
    pos = d.sets["gaia"]["pos"]
    C.pk = D["A"][:, 0] / np.maximum(S.ref.sig(R / S.r0)[:, 0] / (S.ref.M2d * S.r0**2), 1e-300)
    C.b, C.R, C.pos, C.H, C.Rh = D["b"], R, pos, D["H"], Rh
    C.x = np.geomspace(0.004, 61, 500)
    C.xi = np.geomspace(pos["Rmin"], pos["Rmax"], 600)
    return C


def fit_density(C, q0):
    """maximum of the count likelihood by BFGS in scaled parameters, gradient by central differences"""
    n = [0]

    def lnl(z):
        q = q0 + SCALE * z
        over = np.sum(np.maximum(LO - q, 0) + np.maximum(q - HI, 0))
        n[0] += 1
        try:
            return C.lnl(np.clip(q, LO, HI)) - 1e3 * over
        except (ValueError, IndexError, FloatingPointError):
            return -1e6

    fun = lambda z: -lnl(z)
    H = 0.15
    grad = lambda z: np.array([(fun(z + H * e) - fun(z - H * e)) / (2 * H) for e in np.eye(5)])
    r = minimize(fun, np.zeros(5), jac=grad, method="BFGS", options=dict(gtol=0.05, maxiter=40))
    return np.clip(q0 + SCALE * r.x, LO, HI), -float(r.fun), n[0], float(np.abs(grad(r.x)).max())


def best_alpha(S, d, base, iso, r0, ra, mu, a0, y0, b0):
    """profile over alpha (and v0, d): quadratic through three points, repeated until the peak is inside them"""
    seen = {}

    def ev(a):
        """ln L maximised over v0 and d at alpha = a (cached); -1e9 if the model cannot keep the fixed density."""
        a = round(float(a), 4)
        if a not in seen:
            ff = form(base, r0, ra, a, mu)
            if X.keeps_rho(ff, iso, r0) > 0.02:
                seen[a] = (-1e9, None)
            else:
                b = (
                    dict(b0, r0=r0)
                    if y0 is None
                    else dict(b0, r0=r0, v0=float(np.exp(y0[0])), d=float(np.exp(y0[1])))
                )
                v, F, f, y, _ = X.profile(ff, d, b, S.P)
                seen[a] = (v, y)
        return seen[a][0]

    a, h = a0, 0.25 * abs(a0) + 0.1
    for _ in range(6):
        y = [ev(a - h), ev(a), ev(a + h)]
        if min(y) < -1e8:
            good = [k for k in seen if seen[k][0] > -1e8]
            a = max(good, key=lambda k: seen[k][0]) if good else 0.5 * a
            h *= 0.5
            continue
        c = y[0] - 2 * y[1] + y[2]
        st = 0.5 * (y[0] - y[2]) / c if c < 0 else np.sign(y[2] - y[0]) * 2
        new = a + h * float(np.clip(st, -2, 2))
        ev(new)
        a = max(seen, key=lambda k: seen[k][0])
        if c < 0 and abs(st) <= 1:
            break
    a = max(seen, key=lambda k: seen[k][0])
    return seen[a][0], a, seen[a][1], len(seen)


def analyse(S, d, Rh, q0=None, verbose=True):
    """Full analysis of one cluster, real or fake: density, anisotropy, black-hole profile, 95% limit. Returns a dictionary."""
    t = time.time()
    # 1. density from the counts
    C = counts(S, d, Rh)
    q, lc, n, gr = fit_density(C, S.q if q0 is None else q0)
    g, nh, mh = C.rings(q)
    t1 = time.time()
    r0 = float(np.exp(q[2]))
    base = mkbase(q)
    iso = CLForm(base)
    b0 = dict(S.best)
    # 2. anisotropy: isotropic reference, then the best alpha for each ra
    i0, _, _, yi, _ = X.profile(iso, d, dict(b0, r0=r0), S.P)
    scan = {
        ra: best_alpha(
            S, d, base, iso, r0, ra, 0.0, {1.0: -0.45, 2.0: -1.1, 3.0: -1.9, 5.0: -3.0}[ra], yi, b0
        )
        for ra in RAS
    }
    ra = max(scan, key=lambda k: scan[k][0])
    L0, al, y, _ = scan[ra]
    # 3. black-hole profile at the best ra, with alpha, v0 and d refitted for each mass
    prof, als = [[0.0, 0.0]], [al]
    t2 = time.time()
    k = scan[ra][3]
    for mu in BH:
        v, al, y, m = best_alpha(S, d, base, iso, r0, ra, mu, al, y, b0)
        prof.append([mu, v - L0])
        als.append(al)
        k += m
        if v - L0 < max(z[1] for z in prof) - 3:
            break
    i = int(np.argmax([z[1] for z in prof]))
    T = form(base, r0, ra, als[0]).table(np.ones(1))
    out = dict(
        q=q.tolist(),
        lnL_counts=lc,
        n_dens=n,
        grad=gr,
        chi2_hst=float(((nh - mh) ** 2 / mh).sum()),
        chi2_gaia=float(((g[:, 1] - g[:, 2]) ** 2 / g[:, 2]).sum()),
        lnL0=L0,
        gain_iso=L0 - i0,
        ra=ra,
        alpha=als,
        scan={str(a): list(v[:2]) for a, v in scan.items()},
        TR=rings_TR(T, dict(b0, r0=r0), d).tolist(),
        prof=prof,
        gain=prof[i][1],
        mu=prof[i][0],
        limit=limit(prof),
        v0=float(np.exp(scan[ra][2][0])),
        d=float(np.exp(scan[ra][2][1])),
        t_dens=t1 - t,
        seconds=time.time() - t,
    )
    if verbose:
        print(
            f"  counts: chi2 HST {out['chi2_hst']:.1f}/7 Gaia {out['chi2_gaia']:.1f}/14, q {np.round(q, 3)} ({n} evals, {t1 - t:.0f} s, gradient {gr:.2g})\n  anisotropy: ra {ra} alpha {als[0]:.2f}, {out['gain_iso']:.1f} above isotropic; by ra { {a: (round(v[0] - i0, 1), round(v[1], 2)) for a, v in scan.items()} }; T/R {np.round(out['TR'], 3)}"
            f"\n  v0 {out['v0']:.3f} d {out['d']:.3f} | BH profile {[(m, round(v, 1)) for m, v in prof]} alpha {np.round(als, 2)} | gain {out['gain']:.1f} at {out['mu']}, 95% limit {out['limit']:.4f} | {out['seconds']:.0f} s",
            flush=True,
        )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("check", "real"))
    ap.add_argument("--bh", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=20001)
    ap.add_argument("--start2", action="store_true")
    a = ap.parse_args()
    S = Setup()
    if a.stage == "real":
        print("M4")
        r = analyse(S, S.data, S.Rh)
        json.dump(r, open(X.OUT.replace(".json", "_real.json"), "w"))
    else:
        mk, Rh, sh = S.draw(a.bh, a.seed)
        g, m = mk.sets["gaia"], S.data.sets["gaia"]
        print(
            f"fake BH {a.bh} seed {a.seed}: true s_hst {sh:.3f}; Gaia stars {len(g['R'])} (M4 {len(m['R'])}); truth q {np.round(S.q, 3)} ra {RA} alpha {AL} T/R {np.round(rings_TR(S.ref.table(np.ones(1)), S.best, S.data), 3)}",
            flush=True,
        )
        r = analyse(S, mk, Rh)
        r.update(bh=a.bh, seed=a.seed, s_true=sh)
        json.dump(r, open(X.OUT.replace(".json", f"_check_{a.bh}_{a.seed}.json"), "w"))
        if a.start2:
            q2, l2, n, gr = fit_density(counts(S, mk, Rh), np.array([6.5, 1.2, np.log(1.4), -3, -0.8]))
            print(
                f"  density from another start: lnL {l2:.2f} against {r['lnL_counts']:.2f}, q {np.round(q2, 3)} ({n} evals, gradient {gr:.2g})"
            )
