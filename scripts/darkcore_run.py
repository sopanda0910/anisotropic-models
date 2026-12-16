"""Central dark mass of free size (gcdf/darkcore.py): fake clusters, then M4. Criteria and statistics: PLAN.md 2026-12-14.
Usage: PYTHONPATH=. .venv/Scripts/python scripts/darkcore_run.py mocks --truth none --n 10 --seed 1000 | real --passed
"""

import os
import sys
import copy
import json
import time
import argparse
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
from gcdf import likelihood as LK  # noqa: E402
from gcdf.darkcore import Base, DarkCore  # noqa: E402
from gcdf.freeform import FreeForm, Fit  # noqa: E402
from freeform_run import load, rings_TR, count_chi2  # noqa: E402
from fit_star_residuals import velocity_rows  # noqa: E402
from escaper_run import (
    set_field,
    set_mask,
    apply_h,
    strip_h,
    measure_h,
    stage1,
    model_at,
    scales,
    per_star,
)  # noqa: E402

A_GRID = (0.0, 0.25, 0.5, 1.0, 2.0, 4.0)  # arcmin
MU_GRID = (0.005, 0.01, 0.02, 0.04, 0.07)
BH_GRID = (0.0025, 0.005, 0.01, 0.02, 0.04)
BH_FINE = (
    0.0025,
    0.005,
    0.0075,
    0.01,
    0.0125,
    0.015,
    0.0175,
    0.02,
    0.04,
)  # --fine: C3 retest (PLAN.md 2026-12-15)
LAM, S_PRIOR = (3.0, 3.0), (1.1, 0.15)
DROP = 3.0  # a scan in mass stops this far below its maximum (the limit needs 1.353)
H = np.array([0.01, 0.01, 0.05])  # steps of ln v0, ln d, s_hst


class Scan:
    """profile likelihood over tiles, tail, field, fractions, v0, d, s_hst for any dark mass on one stellar density"""

    def __init__(self, data, b, p, P):
        self.data, self.b, self.P = data, b, P
        self.base = Base(model_at(p))
        self.sd = LK.d_prior_sd(P) / P["D"]
        self.y0 = np.array([np.log(b["v0"]), np.log(b["d"]), b["s_hst"]])
        self.x0 = self.mid = None
        self.Hi = None
        self.nfit = 0
        ff = FreeForm(DarkCore(self.base))
        self.ref = ff
        f, g = self.fit(ff, self.y0)
        G = []
        for k in range(3):  # Hessian of the profile in (ln v0, ln d, s_hst), once
            y = self.y0.copy()
            y[k] += 2 * H[k]
            G.append((self.fit(ff, y)[1] - g) / (2 * H[k]))
        Q = 0.5 * (np.array(G) + np.array(G).T)
        w, U = np.linalg.eigh(-Q)
        self.Hi = (U / np.maximum(w, 30.0)) @ U.T
        self.null = self.run(())

    def prior(self, y):
        u, v = (y[1] - np.log(self.P["D"])) / self.sd, (y[2] - S_PRIOR[0]) / S_PRIOR[1]
        return -0.5 * (u * u + v * v), np.array([0, -u / self.sd, -v / S_PRIOR[1]])

    def F(self, ff, y):
        """Fit object for model ff at y = (ln v0, ln d, s_hst)."""
        return Fit(
            ff, self.data, dict(self.b, v0=float(np.exp(y[0])), d=float(np.exp(y[1])), s_hst=float(y[2]))
        )

    def fit(self, ff, y, x0=None):
        """profile objective and its gradient in y (tiles fixed at the optimum: envelope theorem, central differences)"""
        F = self.F(ff, y)
        f = F.fit(*LAM, x0=self.x0 if x0 is None else x0, mid=self.mid)
        self.nfit += 1
        self.last = (F, f)
        if self.x0 is None:
            self.x0 = f["x"]
            self.mid = f["x"][0]
        c, x = ff.collapse(f["w"]), np.r_[0.0, f["x"][ff.K :]]
        g = np.array(
            [
                (self.F(c, y + H * e).lnl(x)[0] - self.F(c, y - H * e).lnl(x)[0]) / (2 * h)
                for h, e in zip(H, np.eye(3))
            ]
        )
        pr = self.prior(y)
        return f["obj"] + pr[0], g + pr[1]

    def state(self, r):
        """(Fit, solution) of a result of run, whose star tables were not kept (35 MB each)"""
        ff = (
            FreeForm(DarkCore(self.base, [(m, a / self.b["r0"]) for m, a in r["parts"]]))
            if r["parts"]
            else self.ref
        )
        return self.F(ff, r["y"]), r["state"][1]

    def run(self, parts, y=None, near=None):
        """parts [(mu, a in arcmin)]; near: result of a similar model to start from; returns dict(lnL, y, parts, state)"""
        if near is not None:
            y = near["y"] if y is None else y
        x0 = None if near is None else near["state"][1]["x"]
        ff = FreeForm(DarkCore(self.base, [(m, a / self.b["r0"]) for m, a in parts])) if parts else self.ref
        if y is None:
            y = (self.null["y"] if hasattr(self, "null") else self.y0).copy()
            y[0] -= 0.8 * sum(m for m, _ in parts)
        Hi = self.Hi.copy()
        best = None
        f, g = self.fit(ff, y, x0)
        best = (f, y, self.last)
        for _ in range(6):
            st = Hi @ g
            st *= min(1.0, 1.0 / np.max(np.abs(st) / (12 * H)))
            if g @ st < 0.06:
                break
            y2 = y + st
            y2[2] = np.clip(y2[2], 0.6, 2.2)
            f2, g2 = self.fit(ff, y2, best[2][1]["x"])
            s, d = y2 - y, g - g2  # BFGS on -profile
            if s @ d > 1e-10:
                r = 1 / (s @ d)
                I = np.eye(3)
                Hi = (I - r * np.outer(s, d)) @ Hi @ (I - r * np.outer(d, s)) + r * np.outer(s, s)
            if f2 > best[0]:
                best = (f2, y2, self.last)
                y, f, g = y2, f2, g2
            else:
                Hi = Hi * 0.4
                if f - f2 > 0.5 and np.max(np.abs(s / H)) < 0.1:
                    break
        return dict(lnL=float(best[0]), y=best[1], parts=[list(q) for q in parts], state=(None, best[2][1]))


def summary(sc, r, data):
    """Key numbers of one fitted model: scales, sigma_T/sigma_R by ring, count chi-square, data/model dispersion by ring."""
    F, f = sc.state(r)
    T = F.ff.table(f["w"])
    rows = [
        q for q in velocity_rows(T, data, F.best, "m") if q["errors"] == "fitted" and q["group"] == "ring"
    ]
    return dict(
        lnL=r["lnL"],
        v0=float(np.exp(r["y"][0])),
        d=float(np.exp(r["y"][1])),
        s_hst=float(r["y"][2]),
        parts=r["parts"],
        ok=f["ok"],
        TR=rings_TR(T, F.best, data).tolist(),
        chi2_n=count_chi2(F, f["x"]),
        unbound=F.ff.unbound(f["w"]),
        rings=[
            [q["set"], round(q["R"], 2), q["lam"], q["e_lam"]] for q in rows if q["set"] in ("hst", "gaia")
        ],
    )


def analyse(data, b, p0, P, starts=None):
    """Full analysis of one cluster: density and scales, then a grid in (mass, size) of the central dark mass.

    Returns (dictionary of results, Scan object, all fits by (mass fraction, size [arcmin])).
    """
    t0 = time.time()
    L1, p, n, _ = stage1(data, b, starts or [p0], P)
    b = scales(p, b)
    sc = Scan(data, b, p, P)
    t1 = time.time()
    one = {(0.0, 0.0): sc.null}
    for a in A_GRID:
        near, top = None, sc.null["lnL"]
        for mu in MU_GRID:
            r = sc.run(((mu, a),), near=near)
            one[(mu, a)] = r
            near = r
            top = max(top, r["lnL"])
            if r["lnL"] < top - DROP:
                break  # too far below the best at this size: larger masses are out
    prof, two = profile_bh(sc, one)
    L0 = sc.null["lnL"]
    k = max(one, key=lambda q: one[q]["lnL"])
    ext = max((q for q in one if q[1] > 0), key=lambda q: one[q]["lnL"])
    bh = max((q for q in one if q[1] == 0 and q[0] > 0), key=lambda q: one[q]["lnL"])
    d = [per_star(F, f["x"]) for F, f in (sc.state(one[k]), sc.state(sc.null))]
    d = d[0] - d[1]
    out = dict(
        p=p.tolist(),
        lnL1=L1,
        gain=one[k]["lnL"] - L0,
        se=float(d.std() * np.sqrt(len(d))),
        best=list(k),
        gain_ext=one[ext]["lnL"] - L0,
        best_ext=list(ext),
        gain_bh=one[bh]["lnL"] - L0,
        best_bh=list(bh),
        grid=[[m, a, r["lnL"] - L0] for (m, a), r in one.items()],
        prof_bh=[[m, v - L0] for m, v in prof],
        limit=limit([[m, v] for m, v in prof]),
        null=summary(sc, sc.null, data),
        top=summary(sc, one[k], data),
        ext_at=[[m, two[m][0]] for m, _ in prof],
        nfit=sc.nfit,
        t1=t1 - t0,
        seconds=time.time() - t0,
    )
    return out, sc, one


def profile_bh(sc, one):
    """profile ln L in the BH mass, maximised over the SAME set of extended masses at every BH mass (PLAN.md 2026-12-15):
    none, or (mu, a) on MU_GRID x A_GRID[a > 0]. Hill climb over grid neighbours, started from the best at the previous BH mass and from none;
    at M_bh = 0 it starts from the best single extended mass of `one`. Returns [(mb, lnL)] and {mb: (best extended, lnL)}.
    """
    AE = [a for a in A_GRID if a > 0]
    cache = {}

    def get(mb, e, near):
        """Cached fit with black hole mb and extended mass e = (mass fraction, size) or None."""
        if (mb, e) not in cache:
            if mb == 0 and (e is None or e in one):
                r = sc.null if e is None else one[e]
            elif mb and e is None and (mb, 0.0) in one:
                r = one[(mb, 0.0)]
            else:
                r = sc.run(((mb, 0.0),) * (mb > 0) + ((e,) if e else ()), near=near)
            cache[(mb, e)] = r
        return cache[(mb, e)]

    def nbrs(e):
        """Neighbours of e in the (mass, size) grid of extended masses."""
        if e is None:
            return [(MU_GRID[0], a) for a in AE]
        i, j = MU_GRID.index(e[0]), AE.index(e[1])
        out = [None] if i == 0 else []
        return out + [
            (MU_GRID[q], AE[k])
            for q, k in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1))
            if 0 <= q < len(MU_GRID) and 0 <= k < len(AE)
        ]

    def climb(mb, e, near):
        """Walk uphill in the grid of extended masses at fixed black-hole mass until no neighbour is better."""
        cur = get(mb, e, near)
        while True:
            cand = [(q, get(mb, q, cur)) for q in nbrs(e)]
            q, r = max(cand, key=lambda t: t[1]["lnL"])
            if r["lnL"] <= cur["lnL"] + 1e-6:
                return e, cur
            e, cur = q, r

    e0 = max((q for q in one if q[1] > 0), key=lambda q: one[q]["lnL"])
    prof, best, top = [], {}, -np.inf
    for mb in (0.0,) + BH_GRID:
        starts = [e0] if mb == 0 else [best[prev][0], None]
        res = [climb(mb, e, (cache.get((prev, e)) if mb else None)) for e in dict.fromkeys(starts)]
        e, r = max(res, key=lambda t: t[1]["lnL"])
        best[mb] = (e, r["lnL"])
        prev = mb
        prof.append((mb, r["lnL"]))
        top = max(top, r["lnL"])
        if r["lnL"] < top - DROP:
            break
    return prof, best


def limit(prof, drop=1.353):
    """one-sided 95% upper limit on the BH mass fraction: where the profile falls `drop` below its maximum (linear in mu between grid points)"""
    m, v = np.array([q for q in prof if q[1] > -1e8]).T
    i = int(np.argmax(v))
    t = v[i] - drop
    for j in range(i, len(m) - 1):
        if v[j + 1] < t:
            return float(m[j] + (m[j + 1] - m[j]) * (v[j] - t) / (v[j] - v[j + 1]))
    return float("inf")


def show(tag, r):
    """Print one line with the gains, the black-hole limit and the scales."""
    n, t = r["null"], r["top"]
    print(
        f"{tag}: gain {r['gain']:.1f} (SE {r['se']:.1f}) at mu {r['best'][0]} a {r['best'][1]}' | extended {r['gain_ext']:.1f} {r['best_ext']} BH {r['gain_bh']:.1f} {r['best_bh'][0]}"
        f" | BH 95% limit {r['limit']:.4f} | s_hst {n['s_hst']:.2f}->{t['s_hst']:.2f} v0 {n['v0']:.2f}->{t['v0']:.2f} d {n['d']:.3f}->{t['d']:.3f} | count chi2 {n['chi2_n']:.0f}->{t['chi2_n']:.0f}"
        f" | {r['nfit']} fits {r['t1']:.0f}+{r['seconds']-r['t1']:.0f} s",
        flush=True,
    )


def mocks(truth, data, best, p, h, hbar):
    """scales of the fake clusters and a function seed -> fake cluster drawn from TRUTH[truth]"""
    parts, sh = TRUTH[truth]
    data = apply_h(data, h, hbar, stars=False)
    mb = scales(p, dict(best, s_los_g4=None, f_out_los=0.0, s_los=1.5, c_gaia=0.0, s_hst=1.1))
    err = {k: v for k, v in mb.items() if k in LK.ERR_KEYS and k != "c_gaia"}
    ff = FreeForm(DarkCore(Base(model_at(p)), [(m, x / mb["r0"]) for m, x in parts]), n=50, nR=100)
    fr = Fit(ff, data, mb).fit_ref()
    T = ff.table(np.ones(ff.K))

    src = data
    if callable(sh):  # true error scale varies with R: noise from C S(R)^2, catalogue errors unchanged
        src = copy.copy(data)
        hst = data.sets["hst"]
        src.sets = dict(data.sets, hst=dict(hst, C=hst["C"] * sh(hst["R"])[:, None] ** 2))

    def draw(s):
        """One fake cluster with seed s, with the field gradient measured on it as for real data."""
        mk, _, _ = LK.mock_positions(
            T,
            src,
            mb["r0"],
            mb["v0"],
            mb["d"],
            fr["w"][0],
            np.exp(fr["x"][ff.K]),
            dict(err, s_hst=1.0 if callable(sh) else sh),
            seed=s,
        )
        if callable(sh):
            assert len(mk.sets["hst"]["R"]) == len(data.sets["hst"]["R"])
            mk.sets["hst"]["C"] = data.sets["hst"]["C"].copy()
        mk = strip_h(mk)
        return apply_h(mk, *measure_h(mk, verbose=False))

    return mb, draw


def rising(R):
    """HST error scale rising to the centre: 2.7 at 0.35' (2.6 there explains the innermost ring by errors alone, PLAN.md), 1.1 outside"""
    return 1.1 + 1.9 * np.exp(-((R / 0.8) ** 2))


TRUTH = dict(
    none=((), 1.1),
    hsterr=((), 1.25),
    core=(((0.03, 0.8),), 1.1),
    bh=(((0.01, 0.0),), 1.1),
    hst155=((), 1.55),
    hstrise=((), rising),
)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("mocks", "real"))
    ap.add_argument("--truth", default="none")
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--seed", type=int, default=1000)
    ap.add_argument("--passed", action="store_true")
    ap.add_argument(
        "--out",
        default="data/interim/NGC6121_dark3",
        help="folder of the mocks, one file per seed; finished seeds are skipped",
    )
    ap.add_argument("--mask", action="store_true", help="real: NGC 6144 cut out")
    ap.add_argument("--fine", action="store_true", help="finer BH mass grid")
    a = ap.parse_args()
    if a.fine:
        BH_GRID = BH_FINE
    m = "_mask" if a.mask and a.stage == "real" else ""
    esc = json.load(open(os.path.join(ROOT, f"data/interim/NGC6121_escaper_real_uneven{m}.json")))
    _, data, best = load()
    P = data.params
    data = set_mask(data) if m else data
    data = set_field(data, *esc["field"][:2])
    h, hbar = measure_h(data, verbose=False)
    p = np.array(esc["B"]["p"])
    if a.stage == "mocks":
        os.makedirs(os.path.join(ROOT, a.out), exist_ok=True)
        mb, draw = mocks(a.truth, data, best, p, h, hbar)
        for s in range(a.seed, a.seed + a.n):
            fn = os.path.join(ROOT, a.out, f"{a.truth}{'_fine' if a.fine else ''}_{s}.json")
            if os.path.exists(fn):
                continue
            mk = draw(s)
            r, _, _ = analyse(mk, mb, p, P)
            r["seed"] = s
            show(f"{a.truth} {s}", r)
            json.dump(r, open(fn + ".tmp", "w"))
            os.replace(fn + ".tmp", fn)
    else:
        assert a.passed
        data = apply_h(data, h, hbar)
        r, sc, one = analyse(data, best, p, P)
        show("M4", r)
        print("grid (mu, a, gain)")
        [print("  ", m, x, round(g, 1)) for m, x, g in r["grid"]]
        print("BH profile", r["prof_bh"])
        print("null", r["null"])
        print("top", r["top"])
        json.dump(
            r,
            open(
                os.path.join(ROOT, f"data/interim/NGC6121_dark_real{'_fine' if a.fine else ''}{m}.json"), "w"
            ),
        )
