"""Per-star likelihood fits of spherical, non-rotating models (THEORY §12.2).

For one cluster, fit a grid of model shapes; for each shape the scales and nuisances
(r0, v0, d, error scales, LOS zero point) are optimised (gcdf.likelihood.fit_scales), with
Gaia star counts (positions=True) and membership handled inside the likelihood.

Families (name: shape parameters):
  king      W0, (g)                              isotropic lowered isothermal (g = 1 King)
  michie    W0, ra                               radial bias outside ra (baseline)
  cl        W0, ra, alpha_out (alpha_in = 0)     beta(E)-Cuddeford-Louis (T.15), either sign
  spes      W0, B, eta, (D)                      isotropic, with potential escapers (Claydon+2019)
  pureL     W0, beta_out                         f1(E) L^(-2 beta(eps)), beta(eps) = beta_out (1 - eps/W0)^2
                                                 (the naive form, THEORY §7.3: central cusp)
  multimass W0, (g, delta, a_low, a_high, f_NS, ra, eta)
                                                 mass segregation (THEORY §14, §14.4): present-day
                                                 mass function components in one potential; each
                                                 star is scored against the component of its own
                                                 mass (gcdf.massfunction.star_masses). Optional
                                                 mass-scaled Michie anisotropy r_a,j = ra mu_j^eta.

Likelihood options (2026-12-12, PLAN.md 2026-12-10 diagnosis; all off by default):
  --los-outlier   broad LOS outlier term, fraction f_out_los fitted
  --los-g4        separate error scale for Gaia RVS ('G4') LOS velocities
  --hst-prior m,s Gaussian prior on s_hst (HST-Gaia cross-match: 1.1,0.15)
  --gaia-crowd    Gaia error scale rising towards the core (c_gaia fitted)
  --centre        fit the cluster centre (dx, dy)
  --fix k=v,...   fix parameters (e.g. s_hst=1)
Numerics (2026-12-13, after the audit; fits made before are not comparable in lnL):
  --nr, --nv      table resolution (default gcdf.vdf.TABLE_NR, TABLE_NV)
  --single-start  one starting point instead of three (likelihood.MULTISTART). The column
                  start_spread is the lnL difference between the two best converged runs.
Outputs:
  data/interim/<cluster>_fitstar_<family>[_<tag>].csv   one row per shape, appended
  --save-perstar  data/interim/perstar/<cluster>_<family>[_<tag>]/<shape>.npz: per-star
                  log-likelihoods at the best fit (for gcdf.confidence.paired_compare, see
                  scripts/model_classes.py)
  --split-mass    single-mass families: split the stars into the multi-mass groups (same
                  table for all), so lnL is comparable with multimass fits
  --sandwich      .../<shape>_sandwich.json: sandwich covariance of the fitted parameters
                  (THEORY §18.1; ~180 extra likelihood evaluations)

Usage:
  PYTHONPATH=. .venv/Scripts/python scripts/fit_star.py NGC288 king --grid "W0=3,4,5,6,7" [--procs 4]
  ... michie --grid "W0=5;ra=2,4,8,16"
  ... NGC6121 multimass --grid "W0=3,4,5;delta=0.25,0.5" --rfrac 1.0 --los-outlier --los-g4
      --hst-prior 1.1,0.15 --gaia-crowd --save-perstar --tag v2
"""
import os
import sys
import json
import time
import argparse
import itertools
import warnings
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE_FREE = ("r0", "v0", "d", "s_gaia", "s_hst", "s_los", "dv_los")


def build(family, par):
    """Self-consistent model of the given family; par holds its shape parameters (model units)."""
    from gcdf.df import (f1_lowered_isothermal, h_isotropic, h_michie, h_cuddeford_louis,
                         alpha_step, h_beta_of_E)
    from gcdf.selfconsistent import solve_mode2
    W0 = par["W0"]
    if family == "multimass":
        from gcdf.multimass import solve_multimass
        from gcdf import massfunction as MF
        m_TO = par.get("m_TO", 0.85)
        mj, Mj, kind = MF.present_day_mf(a_low=par.get("a_low", 0.5), a_high=par.get("a_high", 1.5),
                                         m_TO=m_TO, f_NS=par.get("f_NS", 0.05), f_BH=par.get("f_BH", 0.0))
        m = solve_multimass(mj, Mj, W0, g=par.get("g", 1.0), delta=par.get("delta", 0.5),
                            ra=par.get("ra"), eta=par.get("eta", 0.0))
        m.kind, m.m_TO = kind, m_TO
        return m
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


def _r_half_proj(model):
    """Projected half-mass radius of a model (or of one multi-mass component), model units."""
    Rg = np.geomspace(model.r[1], model.r_t * 0.99, 200)
    S = model.project(Rg)["Sigma"]
    cum = np.concatenate([[0], np.cumsum(0.5 * (S[1:] * Rg[1:] + S[:-1] * Rg[:-1]) * np.diff(Rg))])
    return float(np.interp(0.5 * cum[-1], cum, Rg))


def tables_for(family, m, data, name, split_mass=False, nR=None, nV=None):
    """VDF table(s) and the data they apply to. Single-mass: one table. Multi-mass: data split
    by each star's mass component, one table per component used (THEORY §14.4).
    split_mass (single-mass families): split the data into the same mass groups but score all
    groups with the one table. The star-count and membership terms are then evaluated per
    group in both cases, so single- and multi-mass likelihoods are directly comparable
    (scripts/model_classes.py). Multi-mass always splits."""
    from gcdf.vdf import vdf_table, TABLE_NR, TABLE_NV
    from gcdf import likelihood as LK
    from gcdf import massfunction as MF
    res = dict(nR=nR or TABLE_NR, n=nV or TABLE_NV, keep3=False)
    if family != "multimass" and not split_mass:
        return vdf_table(m, **res), data, m, {}
    m_TO = getattr(m, "m_TO", 0.85)
    masses = MF.star_masses(data, name, m_TO=m_TO)
    comp = {k: MF.ms_component(v, m_TO) for k, v in masses.items()}
    sdata = LK.split_by_component(data, comp)
    used = sorted({s["comp"] for s in sdata.sets.values()})
    if family != "multimass":
        T1 = vdf_table(m, **res)
        T = {key: T1 for key in sdata.sets}
        return T, sdata, m, {f"n_{key}": len(s["R"]) for key, s in sdata.sets.items()}
    tabs = {j: vdf_table(m.component(j), **res) for j in used}
    T = {key: tabs[s["comp"]] for key, s in sdata.sets.items()}
    counts = {}
    for key, s in sdata.sets.items():
        counts[f"n_{key}"] = len(s["R"])
    for j in used:
        counts[f"m_comp{j}"] = float(m.mj[j])
    # the component holding most stars sets the starting r0 (r_h match)
    jmain = max(used, key=lambda j: sum(len(s["R"]) for s in sdata.sets.values() if s["comp"] == j))
    return T, sdata, m.component(jmain), counts


def shape_label(par):
    return "_".join(f"{k}{v:g}" for k, v in par.items())


def run_one(args):
    """Fit the scales of one model shape to the stars; returns one row of the results table (ok=False if it failed)."""
    name, family, par, positions, rfrac, opts = args
    from gcdf import likelihood as LK
    from gcdf.vdf import TABLE_NR, TABLE_NV
    LK.limit_threads(opts.get("procs", 1))
    t = time.time()
    try:
        m = build(family, par)
        data = LK.load_stars(name, positions=positions, R_max_frac_rt=rfrac)
        nR, nV = opts.get("nr") or TABLE_NR, opts.get("nv") or TABLE_NV
        split = bool(opts.get("split_mass")) or family == "multimass"
        T, data, mref, extra = tables_for(family, m, data, name, split, nR, nV)
        x0 = dict(r0=data.params["rhl_arcmin"] / _r_half_proj(mref))
        x0.update(opts.get("x0") or {})
        free, fixed, priors = opts["free"], opts["fixed"], opts["priors"]
        info = {}
        best, tot, parts = LK.fit_scales(T, data, x0=x0, free=free, fixed=fixed, priors=priors, info=info,
                                         starts=({},) if opts.get("single_start") else LK.MULTISTART)
        # everything that must agree for two fits to be comparable (checked by model_classes.py);
        # `selection` is bumped whenever load_stars changes which stars or cells enter
        setup = json.dumps(dict(free=sorted(free), fixed=fixed, priors=priors, split_mass=split, nR=nR,
                                nV=nV, rfrac=rfrac, positions=bool(positions), selection="2026-12-13b"),
                           sort_keys=True)
        row = dict(family=family, **par, rfrac=rfrac, lnL=tot, **{f"lnL_{k}": v for k, v in parts.items()},
                   **{k: float(v) for k, v in best.items() if v is not None}, r_t_model=float(m.r_t),
                   rt_arcmin=float(m.r_t * best["r0"]), seconds=time.time() - t, ok=True, **extra,
                   start_spread=info["spread"], opts=setup)
        if opts.get("save_perstar") or opts.get("sandwich"):
            from gcdf import confidence as CF
            od = opts["perstar_dir"]
            os.makedirs(od, exist_ok=True)
            lab = shape_label(par)
            if opts.get("save_perstar"):
                ps = LK.ParamSpace(data, free, fixed, x0=best)
                pv = CF.per_star_vector(T, ps.data_for(data, dict(ps.start, **best)),
                                        dict(ps.start, **best), priors=priors)
                np.savez_compressed(os.path.join(od, lab + ".npz"), ell=pv["ell"], parent=pv["parent"],
                                    R=pv["R"], total=pv["total"], par=json.dumps(par), setup=setup,
                                    best=json.dumps({k: float(v) for k, v in best.items() if v is not None}))
            if opts.get("sandwich"):
                res = CF.sandwich(T, data, best, free, fixed, priors)
                CF.save_sandwich(res, os.path.join(od, lab + "_sandwich.json"))
                for r in res["table"].itertuples():
                    row[f"se_{r.param}"] = r.se
            row["seconds"] = time.time() - t
    except Exception as exc:  # record failures (e.g. a shape with no solution)
        row = dict(family=family, **par, lnL=np.nan, ok=False, error=repr(exc)[:200], seconds=time.time() - t)
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items() if k != "opts"}, flush=True)
    return row


def parse_grid(s):
    """"W0=4,5;g=1,2" -> list of dictionaries, one per combination."""
    out = {}
    for part in s.split(";"):
        k, v = part.split("=")
        out[k.strip()] = [float(x) for x in v.split(",")]
    keys = list(out)
    return [dict(zip(keys, c)) for c in itertools.product(*[out[k] for k in keys])]


def likelihood_options(a):
    """Command-line options -> (free parameters, fixed values, priors)."""
    free = list(BASE_FREE)
    if a.los_outlier:
        free.append("f_out_los")
    if a.los_g4:
        free.append("s_los_g4")
    if a.gaia_crowd:
        free.append("c_gaia")
    if a.centre:
        free += ["dx", "dy"]
    fixed = {}
    if a.fix:
        for kv in a.fix.split(","):
            k, v = kv.split("=")
            fixed[k.strip()] = float(v)
    free = [k for k in free if k not in fixed]
    priors = {}
    if a.hst_prior:
        mu, sd = (float(x) for x in a.hst_prior.split(","))
        priors["s_hst"] = (mu, sd)
    return free, fixed, priors


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("family")
    ap.add_argument("--grid", required=True)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--no-positions", action="store_true")
    ap.add_argument("--rfrac", type=float, default=0.5, help="use stars inside rfrac x catalogue r_t")
    ap.add_argument("--los-outlier", action="store_true")
    ap.add_argument("--los-g4", action="store_true")
    ap.add_argument("--gaia-crowd", action="store_true")
    ap.add_argument("--centre", action="store_true")
    ap.add_argument("--hst-prior", default=None, help="mean,sd of a Gaussian prior on s_hst")
    ap.add_argument("--fix", default=None, help="k=v,... fixed parameters")
    ap.add_argument("--x0", default=None, help="k=v,... starting values (e.g. from an earlier fit)")
    ap.add_argument("--tag", default="", help="suffix of the output CSV and per-star directory")
    ap.add_argument("--save-perstar", action="store_true")
    ap.add_argument("--sandwich", action="store_true")
    ap.add_argument("--split-mass", action="store_true",
                    help="single-mass families: split stars into the multi-mass groups (comparable lnL)")
    ap.add_argument("--nr", type=int, default=None, help="radial nodes of the velocity tables")
    ap.add_argument("--nv", type=int, default=None, help="velocity cells per axis (even)")
    ap.add_argument("--single-start", action="store_true", help="one starting point instead of three")
    a = ap.parse_args()
    free, fixed, priors = likelihood_options(a)
    stem = f"{a.name}_fitstar_{a.family}" + (f"_{a.tag}" if a.tag else "")
    opts = dict(free=free, fixed=fixed, priors=priors, save_perstar=a.save_perstar, sandwich=a.sandwich,
                split_mass=a.split_mass, nr=a.nr, nv=a.nv, single_start=a.single_start, procs=a.procs,
                perstar_dir=os.path.join(ROOT, "data", "interim", "perstar", stem),
                x0={k: float(v) for k, v in (kv.split("=") for kv in a.x0.split(","))} if a.x0 else None)
    grid = parse_grid(a.grid)
    jobs = [(a.name, a.family, par, not a.no_positions, a.rfrac, opts) for par in grid]
    if a.procs > 1 and len(jobs) > 1:
        from multiprocessing import Pool
        with Pool(min(a.procs, len(jobs))) as pool:
            rows = pool.map(run_one, jobs)
    else:
        rows = [run_one(j) for j in jobs]
    out = os.path.join(ROOT, "data", "interim", stem + ".csv")
    df = pd.DataFrame(rows)
    if os.path.exists(out):
        df = pd.concat([pd.read_csv(out), df], ignore_index=True)
    df.to_csv(out, index=False)
    print(f"wrote {out}")
