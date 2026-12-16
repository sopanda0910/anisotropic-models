"""Where does anisotropy help? Stored v3 fits of M4 split into velocity and star-count parts.

For each stored fit, at its fitted parameters (no refitting):
  dlnL_vel   ln L of the velocities given the radii, cluster fraction free in each radial cell
             (load_stars(positions=False)), relative to the best King fit;
  chi2_n     chi-square of the Gaia star counts (fit_star_residuals.count_rows);
  T/R        predicted sigma_T/sigma_R (intrinsic), averaged over the Gaia stars of each annulus.
Parameters are the joint (velocity + counts) best fits, so dlnL_vel is not a maximum.
Usage: PYTHONPATH=. .venv/Scripts/python scripts/aniso_split.py
"""
import json
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_star import ROOT, build, tables_for  # noqa: E402
from fit_star_residuals import count_rows  # noqa: E402
from gcdf import likelihood as LK  # noqa: E402

ANN = ((2, 6), (6, 12), (12, 20))

if __name__ == "__main__":
    name = "NGC6121"
    d = os.path.join(ROOT, "data", "interim")
    king = pd.read_csv(f"{d}/{name}_fitstar_king_v3.csv").sort_values("lnL", ascending=False).head(12)
    cl = pd.read_csv(f"{d}/{name}_fitstar_cl_v3.csv").sort_values("lnL", ascending=False).head(14)
    full = LK.load_stars(name, positions=True, R_max_frac_rt=1.0)
    vel = LK.load_stars(name, positions=False, R_max_frac_rt=1.0)
    Rg = vel.sets["gaia"]["R"]
    rows = []
    for fam, df in (("king", king), ("cl", cl)):
        for _, f in df.iterrows():
            par = {k: float(f[k]) for k in ("W0", "g", "ra", "alpha_out") if k in f and np.isfinite(f[k])}
            m = build(fam, par)
            best = {k: float(f[k]) for k in ("r0", "v0", "d") + LK.ERR_KEYS if k in f and np.isfinite(f[k])}
            err = {k: v for k, v in best.items() if k in LK.ERR_KEYS}
            pri = LK.log_prior(best, json.loads(f["opts"])["priors"])
            T, sd, _, _ = tables_for(fam, m, full, name, True)
            chk = LK.loglike(T, sd, best["r0"], best["v0"], best["d"], err) + pri - f["lnL"]
            assert abs(chk) < 0.05, chk
            Tv = T[next(iter(T))]
            _, parts = LK.loglike(Tv, vel, best["r0"], best["v0"], best["d"], err, per_set=True)
            cr = pd.DataFrame(count_rows(T, sd, best, "m"))
            row = dict(family=fam, **par, lnL=f["lnL"], prior=pri, rt=f["rt_arcmin"],
                       **{f"v_{k}": v for k, v in parts.items()})
            row["chi2_n"] = float(np.sum(cr[cr["group"] == "all"]["pull"] ** 2))
            for a, b in ANN:
                x = np.sort(Rg[(Rg >= a) & (Rg < b)])[::20] / best["r0"]
                p = m.project(x)
                row[f"TR_{a}_{b}"] = float(np.mean(p["sig_pmT"]) / np.mean(p["sig_pmR"]))
            rows.append(row)
    t = pd.DataFrame(rows)
    for c in [c for c in t if c.startswith("v_")] + ["lnL"]:
        t["d" + c] = t[c] - t[c].iloc[0]
    t["dvel"] = t[[c for c in t if c.startswith("dv_")]].sum(axis=1)
    t.to_csv(f"{d}/{name}_aniso_split_v3.csv", index=False)
    print(t[["family", "W0", "g", "ra", "alpha_out", "rt", "dlnL", "dvel"] + [c for c in t if c.startswith("dv_")]
            + ["chi2_n"] + [c for c in t if c.startswith("TR_")]].round(3).to_string())
