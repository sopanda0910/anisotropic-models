"""Free-form f(E, L) (gcdf/freeform.py): fake-cluster gates, then the real cluster. Criteria: PLAN.md 2026-12-14.

  mocks   fake clusters at King 4.5/2.25 scales: positions of the Gaia stars and all velocities redrawn, errors, field, HST and
          LOS radii as in the data. Truths share the stellar density: iso; tan (Cuddeford-Louis ra = 3, alpha = -1);
          bh (isotropic + 1% black hole with cusp).
  real    the same analysis of M4 (refuses to run without --gates-passed).
Every case: (lamE, lamk) by 5-fold cross-validation, the fit, sigma_T/sigma_R in rings, held-out gain over the isotropic
reference, count and speed x direction chi-square, and the profile over black-hole mass with the same penalties.
Usage: PYTHONPATH=. .venv/Scripts/python scripts/freeform_run.py mocks --n 6
"""

import os
import sys
import json
import time
import argparse
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
from gcdf import likelihood as LK  # noqa: E402
from gcdf.freeform import FreeForm, Fit  # noqa: E402
from gcdf.mode1 import build_mode1, density_from_mode2  # noqa: E402
from gcdf.vdf import vdf_table  # noqa: E402
from fit_star import build  # noqa: E402
import pandas as pd  # noqa: E402

RINGS = ((0.0, 1.0, "hst"), (2.0, 6.0, "gaia"), (6.0, 12.0, "gaia"), (12.0, 20.0, "gaia"))
LAMS = [(lE, lk) for lE in (3.0, 30.0, 300.0) for lk in (0.3, 3.0, 30.0, 300.0)]
MUS = (0.0, 0.0025, 0.005, 0.01, 0.015, 0.025)
VF = (0.95, 1.0, 1.05)  # v0 factors: for each black-hole mass a parabola through these gives the best v0


def load(shape=(4.5, 2.25)):
    """(King model, star data, best scales) of the stored King fit with (W0, g) = shape."""
    f = pd.read_csv(os.path.join(ROOT, "data/interim/NGC6121_fitstar_king_v3.csv"))
    f = f[np.isclose(f.W0, shape[0]) & np.isclose(f.g, shape[1])].iloc[0]
    best = {k: float(f[k]) for k in ("r0", "v0", "d") + LK.ERR_KEYS if k in f and np.isfinite(f[k])}
    best["s_hst"] = 1.1  # the cross-match value, never the fitted 1.8
    data = LK.load_stars("NGC6121", positions=True, R_max_frac_rt=1.0)
    data.sets["gaia"]["pos"].pop("src", None)  # one completeness curve: the stars are not split by mass
    return build("king", dict(W0=shape[0], g=shape[1])), data, best


def rings_TR(T, best, data):
    """sigma_T/sigma_R of the model table T in the rings RINGS, averaged over the real stars' radii."""
    out = []
    for a, b, k in RINGS:
        R = data.sets[k]["R"]
        R = R[(R >= a) & (R < b)] / best["r0"]
        i = lambda q: np.interp(np.log(R), np.log(T.R), T.mom[q]).mean()
        out.append(np.sqrt(i("sT2") / i("sR2")))
    return np.array(out)


def rings_sig(T, best, data):
    """1D proper-motion dispersion [v0 units] in rings"""
    out = []
    for a, b, k in RINGS:
        R = data.sets[k]["R"]
        R = R[(R >= a) & (R < b)] / best["r0"]
        out.append(np.sqrt(np.interp(np.log(R), np.log(T.R), 0.5 * (T.mom["sT2"] + T.mom["sR2"])).mean()))
    return np.array(out)


def count_chi2(F, x, n=14):
    """Chi-square of the Gaia counts in n logarithmic rings for the solution x."""
    d, K = F.D["gaia"], F.ff.K
    pos = F.data.sets["gaia"]["pos"]
    R = F.data.sets["gaia"]["R"]
    e = np.geomspace(pos["Rmin"], pos["Rmax"], n + 1)
    c = 0.0
    for lo, hi in zip(e[:-1], e[1:]):
        r = np.geomspace(lo, hi, 60)
        q = 2 * np.pi * r * r * LK._completeness_at(pos, r)
        mod = np.trapezoid(
            q
            * (
                F.ff.sig(r / F.best["r0"]) @ np.exp(x[:K]) / (F.ff.M2d * F.best["r0"] ** 2)
                + np.exp(x[K]) * (np.interp(r, *pos["hbar"]) if "hbar" in pos else 1.0)
            ),
            np.log(r),
        )
        c += (np.sum((R >= lo) & (R < hi)) - mod) ** 2 / mod
    return c


class Analysis:
    """Free-form analysis at the density of model m, for every black-hole mass in MUS."""
    def __init__(self, m):
        rho = density_from_mode2(m)
        self.M0 = build_mode1(rho, m.r_t)
        self.rho, self.rt = rho, m.r_t
        self.ff = {mu: FreeForm(self.model(mu)) for mu in MUS}

    def model(self, mu, ra=np.inf, al=0.0):
        return build_mode1(self.rho, self.rt, ra=ra, alpha=al, M_bh=mu * self.M0.M_star)

    def run(self, data, best, lam=None, truth=None, bh=True):
        """Cross-validation of the smoothness, the fit, ring statistics and the black-hole profile. Returns a dictionary."""
        t0 = time.time()
        F = Fit(self.ff[0.0], data, best)
        res = {}
        if lam is None:
            cv = F.cv(LAMS)
            tot = cv.sum(1)
            i = int(np.argmax(tot[:-1]))
            lam = LAMS[i]
            d = cv[i] - cv[-1]
            res.update(
                cv=(tot - tot[-1]).tolist(),
                cv_gain=float(d.sum()),
                cv_se=float(d.std(ddof=1) * np.sqrt(len(d))),
            )
        iso = F.fit_ref()  # the reference isotropic f
        f = F.fit(*lam)
        T = self.ff[0.0].table(f["w"])
        res.update(
            lam=list(lam),
            lnL_iso=iso["lnL"],
            lnL=f["lnL"],
            ok=f["ok"],
            TR=rings_TR(T, best, data).tolist(),
            sig=rings_sig(T, best, data).tolist(),
            chi2_n=count_chi2(F, f["x"]),
            chi2_n_iso=count_chi2(F, iso["x"]),
        )
        if truth is not None:
            res.update(
                TR_true=rings_TR(truth, best, data).tolist(), sig_true=rings_sig(truth, best, data).tolist()
            )
        if bh:
            res["bh"], res["bh_v0"] = [], []
            for mu in MUS:
                y = [
                    (
                        f["obj"]
                        if (mu == 0 and q == 1.0)
                        else Fit(self.ff[mu], data, dict(best, v0=q * best["v0"])).fit(*lam, x0=f["x"])["obj"]
                    )
                    for q in VF
                ]
                c = np.polyfit(np.array(VF) - 1, np.array(y) - y[1], 2)
                z = float(np.clip(-c[1] / (2 * c[0]), -0.1, 0.1)) if c[0] < 0 else 0.0
                res["bh"].append(float(y[1] + np.polyval(c, z)))
                res["bh_v0"].append(1 + z)
        res["seconds"] = time.time() - t0
        return res, F, f


def checks(A, m, F, f, data, best, nmock=100):
    """absolute fit of the velocities: speed x direction counts (hypothesis_tests) and stretch factors per ring"""
    from hypothesis_tests import Outskirts
    from fit_star_residuals import velocity_rows

    T = F.ff.table(f["w"])
    out = {}
    for nm, t in (("free", T), ("king", F.ff.table(np.ones(F.ff.K)))):
        o = Outskirts(m, t, data, best)
        n = o.hist({k: data.sets[k]["u"] for k in o.keys})
        C, B = o.mocks(nmock, np.random.default_rng(7))
        e = C.mean(0) + B.mean(0)
        e *= n.sum((1, 2), keepdims=True) / e.sum((1, 2), keepdims=True)
        rows = [
            q for q in velocity_rows(t, data, best, nm) if q["errors"] == "fitted" and q["group"] == "ring"
        ]
        out[nm] = dict(
            chi2_speed=float(np.sum((n - e) ** 2 / e)),
            seen=n.tolist(),
            expected=e.tolist(),
            rings=[
                {
                    k: q[k]
                    for k in ("set", "R", "n", "lam", "e_lam") + (("lnTR", "e_lnTR") if "lnTR" in q else ())
                }
                for q in rows
            ],
        )
        print(f"  {nm}: speed x direction chi2 {out[nm]['chi2_speed']:.1f} (24 bins)")
        for k in ("hst", "gaia", "los"):
            print(
                f"    {k:4s} needed/model dispersion "
                + "  ".join(f"{q['R']:.2f}': {q['lam']:.3f}+-{q['e_lam']:.3f}" for q in rows if q["set"] == k)
            )
    R = np.array([0.3, 1, 2, 4, 8, 16, 30, 50])
    q = F.ff.sig(R / best["r0"])
    z = (q @ f["w"]) / q.sum(1)
    out["sigma_ratio"] = (z / z[3]).tolist()
    print("  surface density free/King (1 at 4') at", R.tolist(), np.round(z / z[3], 3))
    print(
        "  tile weights (rows ln r_c, columns L/L_c), relative:\n",
        np.round(f["w"][: F.ff.Kt].reshape(len(F.ff.xn), -1) / np.median(f["w"]), 2),
    )
    print("  r_c nodes [arcmin]", np.round(np.exp(F.ff.xn) * best["r0"], 2), flush=True)
    return out


def show(tag, r):
    """Print the results of Analysis.run (with the truth, for fake clusters)."""
    p = lambda v: " ".join(f"{x:.3f}" for x in v)
    print(
        f"{tag}: lam {r['lam']}  held-out gain {r.get('cv_gain', np.nan):.1f}+-{r.get('cv_se', np.nan):.1f}  lnL-iso {r['lnL']-r['lnL_iso']:.1f}"
        f"  count chi2 {r['chi2_n_iso']:.0f}->{r['chi2_n']:.0f}\n    T/R  {p(r['TR'])}"
        + (f" | true {p(r['TR_true'])}" if 'TR_true' in r else "")
        + f"\n    sig  {p(r['sig'])}"
        + (f" | true {p(r['sig_true'])}" if 'TR_true' in r else ""),
        flush=True,
    )
    if "bh" in r:
        b = np.array(r["bh"])
        print(
            "    BH profile (penalised lnL - no BH), mu =",
            MUS,
            ":",
            (b - b[0]).round(1),
            "v0 factor",
            np.round(r["bh_v0"], 3),
            f" {r['seconds']:.0f} s",
            flush=True,
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("mocks", "real"))
    ap.add_argument("--n", type=int, default=6)
    ap.add_argument("--seed", type=int, default=100)
    ap.add_argument("--truths", default="iso,tan,bh")
    ap.add_argument("--gates-passed", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    m, data, best = load()
    A = Analysis(m)
    out = {}
    if a.stage == "mocks":
        mb = dict(
            best, s_los_g4=None, f_out_los=0.0, s_los=1.5
        )  # the mock generator has one LOS error scale, no outliers
        err = {k: v for k, v in mb.items() if k in LK.ERR_KEYS and k != "c_gaia"}
        mb["c_gaia"] = 0.0
        for tr in a.truths.split(","):
            M = A.model(*dict(iso=(0.0,), tan=(0.0, 3.0, -1.0), bh=(0.01,))[tr])
            print(f"truth {tr}: f_min/f_max {M.g_neg:.1e}", flush=True)
            T = vdf_table(M, nR=100, n=50, keep3=False, R_min_frac=2e-5 if tr == "bh" else 1e-3)
            _, _, q = LK.loglike(T, data, best["r0"], best["v0"], best["d"], err, return_q=True)
            N, nf = q["gaia_counts"]
            out[tr] = []
            for s in range(a.n):
                mk, _, _ = LK.mock_positions(
                    T, data, best["r0"], best["v0"], best["d"], N, nf, err, seed=a.seed + s
                )
                r, _, _ = A.run(mk, mb, truth=T)
                out[tr].append(r)
                show(f"{tr} {s}", r)
    else:
        assert (
            a.gates_passed
        ), "run the mocks first; pass --gates-passed only if they met the criteria in PLAN.md"
        lam = None
        for tag, shape, sh in (
            ("4.5/2.25", (4.5, 2.25), 1.1),
            ("5/2", (5, 2), 1.1),
            ("6/1.5", (6, 1.5), 1.1),
            ("4.5/2.25 s_hst=1.3", (4.5, 2.25), 1.3),
        ):
            m, data, best = load(shape)
            best["s_hst"] = sh
            A = Analysis(m)
            r, F, f = A.run(data, best, lam=lam)
            lam = tuple(r["lam"])
            show("M4 " + tag, r)
            r["checks"] = checks(A, m, F, f, data, best)
            out[tag] = r
            np.savez(
                os.path.join(
                    ROOT, f"data/interim/NGC6121_freeform_{tag.replace('/', '_').replace(' ', '_')}.npz"
                ),
                x=f["x"],
                w=f["w"],
                xn=F.ff.xn,
                kn=F.ff.kn,
            )
    js = os.path.join(ROOT, "data/interim", a.out or f"NGC6121_freeform_{a.stage}.json")
    json.dump(out, open(js, "w"))
    print("wrote", js)
