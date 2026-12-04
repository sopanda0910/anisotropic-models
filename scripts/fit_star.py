"""Per-star likelihood fits of spherical, non-rotating models (THEORY §12.2).

For one cluster, fit a grid of model shapes; for each shape the scales and nuisances
(r0, v0, d, error scales, LOS zero point) are optimised (gcdf.likelihood.fit_scales), with
Gaia star counts (positions=True) and membership handled inside the likelihood.

Families (name: shape parameters):
  king      W0                                   isotropic lowered isothermal (g = 1)
  michie    W0, ra                               radial bias outside ra (baseline)
  cl        W0, ra, alpha_out (alpha_in = 0)     beta(E)-Cuddeford-Louis (T.15), either sign
  spes      W0, B, eta, (D)                      isotropic, with potential escapers (Claydon+2019)
  pureL     W0, beta_out                         f1(E) L^(-2 beta(eps)), beta(eps) = beta_out (1 - eps/W0)^2
                                                 (the naive form, THEORY §7.3: central cusp)

Usage:
  PYTHONPATH=. .venv/Scripts/python scripts/fit_star.py NGC288 king --grid "W0=3,4,5,6,7" [--procs 4]
  ... michie --grid "W0=5;ra=2,4,8,16"
Output: data/interim/<cluster>_fitstar_<family>.csv (one row per shape), appended.
"""
import os
import sys
import time
import argparse
import itertools
import warnings
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def build(family, par):
    from gcdf.df import (f1_lowered_isothermal, h_isotropic, h_michie, h_cuddeford_louis,
                         alpha_step, h_beta_of_E)
    from gcdf.selfconsistent import solve_mode2
    W0 = par["W0"]
    f1 = f1_lowered_isothermal(par.get("g", 1.0))
    if family == "king":
        h = h_isotropic()
    elif family == "michie":
        h = h_michie(par["ra"])
    elif family == "cl":
        h = h_cuddeford_louis(par["ra"], alpha_step(0.0, par["alpha_out"], par.get("eps_s", 0.3 * W0)))
    elif family == "spes":
        from gcdf.selfconsistent import solve_spes
        return solve_spes(W0, par["B"], par["eta"], D=par.get("D", 3.0))
    elif family == "pureL":
        b = par["beta_out"]
        h = h_beta_of_E(lambda eps: b * np.clip(1 - eps / W0, 0, 1) ** 2)
    else:
        raise ValueError(family)
    return solve_mode2(f1, h, W0)


def run_one(args):
    name, family, par, positions, rfrac = args
    from gcdf.vdf import vdf_table
    from gcdf import likelihood as LK
    t = time.time()
    try:
        m = build(family, par)
        T = vdf_table(m, nR=36, n=34, keep3=False)
        data = LK.load_stars(name, positions=positions, R_max_frac_rt=rfrac)
        # start r0 so that the model's projected half-mass radius matches the catalogue r_h
        Rg = np.geomspace(m.r[1], m.r_t * 0.99, 200)
        S = m.project(Rg)["Sigma"]
        cum = np.concatenate([[0], np.cumsum(0.5 * (S[1:] * Rg[1:] + S[:-1] * Rg[:-1]) * np.diff(Rg))])
        R_half = float(np.interp(0.5 * cum[-1], cum, Rg))
        best, tot, parts = LK.fit_scales(T, data, x0=dict(r0=data.params["rhl_arcmin"] / R_half))
        row = dict(family=family, **par, rfrac=rfrac, lnL=tot, **{f"lnL_{k}": v for k, v in parts.items()},
                   **{k: float(v) for k, v in best.items()}, r_t_model=float(m.r_t),
                   rt_arcmin=float(m.r_t * best["r0"]), seconds=time.time() - t, ok=True)
    except Exception as exc:  # record failures (e.g. a shape with no solution)
        row = dict(family=family, **par, lnL=np.nan, ok=False, error=repr(exc)[:200], seconds=time.time() - t)
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    return row


def parse_grid(s):
    out = {}
    for part in s.split(";"):
        k, v = part.split("=")
        out[k.strip()] = [float(x) for x in v.split(",")]
    keys = list(out)
    return [dict(zip(keys, c)) for c in itertools.product(*[out[k] for k in keys])]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("family")
    ap.add_argument("--grid", required=True)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--no-positions", action="store_true")
    ap.add_argument("--rfrac", type=float, default=0.5, help="use stars inside rfrac x catalogue r_t")
    a = ap.parse_args()
    grid = parse_grid(a.grid)
    jobs = [(a.name, a.family, par, not a.no_positions, a.rfrac) for par in grid]
    if a.procs > 1 and len(jobs) > 1:
        from multiprocessing import Pool
        with Pool(min(a.procs, len(jobs))) as pool:
            rows = pool.map(run_one, jobs)
    else:
        rows = [run_one(j) for j in jobs]
    out = os.path.join(ROOT, "data", "interim", f"{a.name}_fitstar_{a.family}.csv")
    df = pd.DataFrame(rows)
    if os.path.exists(out):
        df = pd.concat([pd.read_csv(out), df], ignore_index=True)
    df.to_csv(out, index=False)
    print(f"wrote {out}")
