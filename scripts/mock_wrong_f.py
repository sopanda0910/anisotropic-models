"""Mock study of the brief: how wrong can f be before DR4-quality data notice, and how does a
wrong f show itself? (THEORY §17)

1. Base density rho_*(r): a Mode II King-family model (--base), scaled to the cluster with
   r0 from the catalogue half-light radius and v0 from the central dispersion.
2. Truth: a fixed-density (Mode I) model with that rho_* and the anisotropy / BH / DM given
   by --truth. Pseudo-data: the real stars' positions, errors, field mixture and selection,
   with cluster velocities drawn from the truth and Gaia star counts redrawn (Poisson) from
   the truth's surface density x completeness (gcdf.likelihood.mock_positions).
3. Fit the pseudo-data with a grid of fixed-density models that are wrong in one respect:
   Cuddeford-Louis anisotropy (r_a, alpha), BH mass, or dark-halo mass. rho_* is the same in
   every model, so only the kinematics can tell them apart. The scales (r0, v0), the distance
   (with the catalogue prior), the error scales (prior 1.0 +- 0.15 on s_hst; the mock's true
   value is 1) and the LOS zero point are refitted, as in a real fit. --fix-nuisance holds all
   but r0, v0 at their true values (the mode used before 2026-12-13: too optimistic).
4. Record Delta lnL relative to the truth model (refitted the same way), per data set and per
   radial ring, so that each wrong model's discrepancy can be located.

Usage:
  PYTHONPATH=. .venv/Scripts/python scripts/mock_wrong_f.py NGC6121 --base "W0=7.3;g=1" \
      --truth '{"ra": 0, "alpha": 0, "mu_bh": 0, "dm": 0}' --tag null --procs 6 [--only "BH,DM"]
  (ra = 0 means isotropic; ra, a_dm in units of the model half-mass radius r_h; dm = M_DM/M_*
   of an untruncated Plummer halo with scale a_dm; cusp = Bahcall-Wolf normalisation factor.)
Output: data/interim/<g>_mockf_<tag>_<free|fixed>_s<seed>.csv (+ _rings.csv)
"""
import os
import sys
import json
import time
import argparse
import warnings
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
warnings.filterwarnings("ignore")

G = {}   # per-process state (built once by _init)


def model_from_spec(spec, base_m, rho, M_star):
    """Model at the fixed density with the anisotropy, black hole and dark halo named in spec."""
    from gcdf.mode1 import build_mode1, plummer_halo
    rh = base_m.r_half
    ra = spec.get("ra", 0) * rh
    al = spec.get("alpha", 0.0)
    halo = None
    if spec.get("dm", 0) > 0:
        halo = plummer_halo(spec["dm"] * M_star, spec.get("a_dm", 3.0) * rh)
    return build_mode1(rho, base_m.r_t, ra=ra if ra > 0 else np.inf, alpha=al if ra > 0 else 0.0,
                       M_bh=spec.get("mu_bh", 0.0) * M_star, rho_dm=halo,
                       cusp_norm=spec.get("cusp", 1.0))


def _init(args):
    """Worker set-up: draw the fake cluster from the true model and store it in G."""
    from fit_star import build
    from gcdf.mode1 import density_from_mode2, build_mode1
    from gcdf.vdf import vdf_table, TABLE_NR, TABLE_NV
    from gcdf import likelihood as LK
    name, base, truth, seed, fix_nuisance, procs = args
    LK.limit_threads(procs)
    data = LK.load_stars(name, positions=True, R_max_frac_rt=1.0)
    m = build("king", base)
    rho = density_from_mode2(m)
    M_star = build_mode1(rho, m.r_t).M_star
    Mt = model_from_spec(truth, m, rho, M_star)
    Tt = vdf_table(Mt, nR=TABLE_NR, n=TABLE_NV, keep3=False)
    # scales: half-light radius and central line-of-sight dispersion of the catalogue
    P = data.params
    Rg = np.geomspace(m.r[1], m.r_t * 0.99, 300)
    S = np.interp(np.log(Rg), np.log(Tt.R), Tt.Sigma)
    cum = np.concatenate([[0], np.cumsum(0.5 * (S[1:] * Rg[1:] + S[:-1] * Rg[:-1]) * np.diff(Rg))])
    R_half = float(np.interp(0.5 * cum[-1], cum, Rg))
    r0 = P["rhl_arcmin"] / R_half
    v0 = P["sig0"] / np.sqrt(Tt.mom["sz2"][0])
    d = P["D"]
    _, _, q = LK.loglike(Tt, data, r0, v0, d, return_q=True, d_prior=False)
    N_cl, n_f = q["gaia_counts"]
    mock, n1, n2 = LK.mock_positions(Tt, data, r0, v0, d, N_cl, n_f, seed=seed)
    G.update(name=name, data=mock, m=m, rho=rho, M_star=M_star, r0=r0, v0=v0, d=d,
             N=(n1, n2), truth=truth, fix_nuisance=fix_nuisance)


def fit_one(spec):
    """Fit one wrong (or true) model to the fake cluster; returns its table row and ln L of each star."""
    from gcdf.vdf import vdf_table, TABLE_NR, TABLE_NV
    from gcdf import likelihood as LK
    t = time.time()
    row = dict(spec)
    try:
        M = model_from_spec(spec, G["m"], G["rho"], G["M_star"])
        row.update(g_neg=M.g_neg, r_infl=M.r_infl, M_dm_rt=M.M_dm_rt / G["M_star"],
                   M_cusp=M.M_cusp / G["M_star"])
        if M.g_neg < -1e-6:
            row.update(ok=False, error="f < 0 (unphysical)", seconds=time.time() - t)
            return row, None
        T = vdf_table(M, nR=TABLE_NR, n=TABLE_NV, keep3=False)
        if G["fix_nuisance"]:
            free, priors = ("r0", "v0"), None
            fixed = dict(d=G["d"], s_gaia=1.0, s_hst=1.0, s_los=1.0, dv_los=0.0)
        else:                    # what a real fit has to marginalise over; the mock's true s_hst is 1
            free = ("r0", "v0", "d", "s_gaia", "s_hst", "s_los", "dv_los")
            fixed, priors = {}, {"s_hst": (1.0, 0.15)}
        info = {}
        best, tot, parts = LK.fit_scales(T, G["data"], x0=dict(r0=G["r0"], v0=G["v0"]), free=free,
                                         fixed=fixed, d_prior=not G["fix_nuisance"], priors=priors,
                                         starts=LK.MULTISTART, info=info)
        ps = {}
        LK.loglike(T, G["data"], best["r0"], best["v0"], best["d"], LK.ParamSpace.err(best), d_prior=False,
                   per_star=ps)
        row.update(ok=True, lnL=tot, **{f"lnL_{k}": v for k, v in parts.items()},
                   **{k: best[k] for k in ("r0", "v0", "d", "s_gaia", "s_hst", "s_los", "dv_los")},
                   start_spread=info["spread"], seconds=time.time() - t)
        return row, ps
    except Exception as exc:
        row.update(ok=False, error=repr(exc)[:200], seconds=time.time() - t)
        return row, None


def grid(truth):
    """Models to fit: the truth, then anisotropies, black holes and dark haloes."""
    specs = [dict(truth, label="truth")]
    for ra in (1.0, 3.0, 10.0):
        for al in (-1.0, -0.5, -0.25, 0.25, 0.5, 1.0):
            specs.append(dict(ra=ra, alpha=al, mu_bh=truth.get("mu_bh", 0), dm=truth.get("dm", 0),
                              label=f"CL ra={ra:g}rh a={al:+g}"))
    for mu in (0.002, 0.005, 0.01, 0.02, 0.05):
        specs.append(dict(truth, mu_bh=mu, label=f"BH {100 * mu:g}%"))
    for mu in (0.005, 0.01):        # BH limit vs the cusp's normalisation (Binney eq. 8.40 x c)
        for c in (0.5, 2.0):
            specs.append(dict(truth, mu_bh=mu, cusp=c, label=f"BH {100 * mu:g}% cusp x{c:g}"))
    for dm in (0.1, 0.3, 1.0, 3.0):
        specs.append(dict(truth, dm=dm, a_dm=3.0, label=f"DM {dm:g} M*"))
    return specs


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--base", default="W0=7.3;g=1")
    ap.add_argument("--truth", default='{"ra": 0, "alpha": 0, "mu_bh": 0, "dm": 0}')
    ap.add_argument("--tag", default="null")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--procs", type=int, default=6)
    ap.add_argument("--only", default="", help="comma-separated label prefixes to run (truth always kept)")
    ap.add_argument("--fix-nuisance", action="store_true", help="refit only r0 and v0")
    a = ap.parse_args()
    tag = f"{a.tag}_{'fixed' if a.fix_nuisance else 'free'}_s{a.seed}"     # old files (no suffix) are never overwritten
    base = {k: float(v) for k, v in (kv.split("=") for kv in a.base.split(";"))}
    truth = json.loads(a.truth)
    specs = grid(truth)
    if a.only:
        pre = [x.strip() for x in a.only.split(",")]
        specs = [sp for sp in specs if sp["label"] == "truth" or any(sp["label"].startswith(x) for x in pre)]
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(a.procs, initializer=_init, initargs=((a.name, base, truth, a.seed, a.fix_nuisance, a.procs),)) as pool:
        res = []
        for row, ps in pool.imap(fit_one, specs):
            res.append((row, ps))
            print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    _init((a.name, base, truth, a.seed, a.fix_nuisance, 1))      # same mock (deterministic) for the ring bookkeeping
    data = G["data"]
    rows = [r for r, _ in res]
    df = pd.DataFrame(rows)
    ref = df.loc[df.label == "truth", "lnL"].values[0]
    df["dlnL"] = df["lnL"] - ref
    I = os.path.join(ROOT, "data", "interim")
    g = data.params["gaia_name"]
    df.to_csv(os.path.join(I, f"{g}_mockf_{tag}.csv"), index=False)
    # per-ring decomposition relative to the truth fit
    ps_ref = [ps for r, ps in res if r["label"] == "truth"][0]
    ring_rows = []
    for key, s in data.sets.items():
        edges = np.quantile(s["R"], np.linspace(0, 1, 9))
        idx = np.clip(np.searchsorted(edges, s["R"]) - 1, 0, 7)
        Rm = [float(np.median(s["R"][idx == i])) for i in range(8)]
        for (r, ps) in res:
            if ps is None:
                continue
            dl = ps[key] - ps_ref[key]
            for i in range(8):
                ring_rows.append(dict(label=r["label"], set=key, ring=i, R_med=Rm[i],
                                      dlnL=float(dl[idx == i].sum())))
            if key + "_global" in ps:
                ring_rows.append(dict(label=r["label"], set=key, ring=-1, R_med=np.nan,
                                      dlnL=ps[key + "_global"] - ps_ref[key + "_global"]))
    rings = pd.DataFrame(ring_rows)
    rings.to_csv(os.path.join(I, f"{g}_mockf_{tag}_rings.csv"), index=False)
    print(df[["label", "ok", "dlnL", "g_neg", "r0", "v0"]].round(3).to_string())
    print(f"mock: {G['N'][0]} cluster + {G['N'][1]} field Gaia stars; r0={G['r0']:.3f}' v0={G['v0']:.3f} km/s;"
          f" total {time.time() - t0:.0f} s")
