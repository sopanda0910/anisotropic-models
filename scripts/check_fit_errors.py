"""Checks to run before any new fit to real data (PLAN.md 2026-12-13). No real-data fits here.

  regression   One likelihood evaluation each, M4, King W0 = 6, g = 1.5 at the parameters fitted
               on 2026-12-10: (a) old star selection and old table size must give
               lnL = -190217.197; (b) the new selection and table, for the record (no target:
               the stars and the LOS cells differ).
  mocks        Fit mock M4 catalogues (HST + LOS stars only, for speed) drawn from a known King
               model. Compares the scatter of the fitted r0, v0, d over the mocks with the quoted
               errors: THEORY §18.1 says `se` must not be smaller than the scatter. `pull` =
               (fit - truth) / se should have mean ~0 and sd <= 1. The mocks are drawn from a finer
               table than the one fitted, so the table's own error is included.
               d has no prior here; s_hst has one (1.0 +- 0.15 around the mock's true value 1).

Usage:
  PYTHONPATH=. .venv/Scripts/python scripts/check_fit_errors.py regression
  PYTHONPATH=. .venv/Scripts/python scripts/check_fit_errors.py mocks --n 12 --procs 4
Output: data/interim/check_fit_errors.csv (mocks)
"""
import os
import sys
import argparse
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

NAME, SHAPE = "NGC6121", dict(W0=6.0, g=1.5)
TRUE = dict(r0=2.47, v0=4.56, d=1.85)
LNL_OLD = -190217.197
G = {}


def regression():
    """Check that the old settings reproduce the stored ln L, and print the value with the new ones."""
    from fit_star import build
    from gcdf import likelihood as LK
    from gcdf.vdf import vdf_table, TABLE_NR, TABLE_NV
    df = pd.read_csv(os.path.join(ROOT, "data", "interim", f"{NAME}_fitstar_king_all.csv"))
    q = df[(df.W0 == SHAPE["W0"]) & (df.g == SHAPE["g"])].iloc[0]
    err = {k: float(q[k]) for k in ("s_gaia", "s_hst", "s_los", "dv_los")}
    m = build("king", SHAPE)
    ok = True
    for lab, legacy, nR, n in (("old", True, 36, 34), ("new", False, TABLE_NR, TABLE_NV)):
        data = LK.load_stars(NAME, R_max_frac_rt=1.0, positions=True, legacy=legacy)
        T = vdf_table(m, nR=nR, n=n, keep3=False)
        tot, parts = LK.loglike(T, data, float(q.r0), float(q.v0), float(q.d), err, per_set=True)
        print(f"{lab}: lnL = {tot:.3f}", {k: round(v, 3) for k, v in parts.items()}, data.summary(), flush=True)
        if legacy:
            ok = abs(tot - LNL_OLD) < 0.01
            print(f"     expected {LNL_OLD}: {'PASS' if ok else 'FAIL'}", flush=True)
    return ok


def _init(procs):
    """Worker set-up: fine table for drawing, normal table for fitting."""
    from fit_star import build
    from gcdf import likelihood as LK
    from gcdf.vdf import vdf_table, TABLE_NR, TABLE_NV
    LK.limit_threads(procs)
    m = build("king", SHAPE)
    G["T_true"] = vdf_table(m, nR=2 * TABLE_NR, n=TABLE_NV, keep3=False)
    G["T_fit"] = vdf_table(m, nR=TABLE_NR, n=TABLE_NV, keep3=False)
    G["data"] = LK.load_stars(NAME, R_max_frac_rt=1.0, use=("hst", "los"))


def one(seed):
    """Draw and fit one fake data set; returns the values and their error estimates."""
    from gcdf import likelihood as LK
    from gcdf import confidence as CF
    mock = LK.mock_like(G["T_true"], G["data"], TRUE["r0"], TRUE["v0"], TRUE["d"], seed=seed)
    free = ("r0", "v0", "d", "s_hst", "s_los", "dv_los")
    priors, info = {"s_hst": (1.0, 0.15)}, {}
    best, tot, _ = LK.fit_scales(G["T_fit"], mock, x0=TRUE, free=free, d_prior=False, priors=priors,
                                 starts=LK.MULTISTART, info=info)
    res = CF.sandwich(G["T_fit"], mock, best, free, priors=priors, d_prior=False)
    row = dict(seed=seed, lnL=tot, start_spread=info["spread"], h_posdef=res["h_posdef"])
    for r in res["table"].itertuples():
        row.update({r.param: r.value, f"se_{r.param}": r.se, f"se_model_{r.param}": r.se_model,
                    f"se_sandwich_{r.param}": r.se_sandwich, f"se_opg_{r.param}": r.se_opg})
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    return row


def mocks(n, procs, seed0):
    """Compare the scatter over n fakes with the quoted errors, and print the pulls."""
    from multiprocessing import Pool
    with Pool(procs, initializer=_init, initargs=(procs,)) as pool:
        df = pd.DataFrame(list(pool.imap(one, range(seed0, seed0 + n))))
    out = os.path.join(ROOT, "data", "interim", "check_fit_errors.csv")
    df.to_csv(out, index=False)
    rows = []
    for k, t in dict(TRUE, s_hst=1.0, s_los=1.0, dv_los=0.0).items():
        pull = (df[k] - t) / df[f"se_{k}"]
        rows.append(dict(param=k, truth=t, mean=df[k].mean(), scatter=df[k].std(ddof=1),
                         **{e: df[f"{e}_{k}"].median() for e in ("se", "se_model", "se_sandwich", "se_opg")},
                         pull_mean=pull.mean(), pull_sd=pull.std(ddof=1)))
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    print(f"scatter itself is known to ~{100 / np.sqrt(2 * (n - 1)):.0f}% from {n} mocks; "
          f"largest start_spread {df.start_spread.max():.2f}; H not positive definite in "
          f"{int((~df.h_posdef.astype(bool)).sum())}")
    print(f"wrote {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("regression", "mocks"))
    ap.add_argument("--n", type=int, default=12)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--seed0", type=int, default=100)
    a = ap.parse_args()
    if a.what == "regression":
        sys.exit(0 if regression() else 1)
    mocks(a.n, a.procs, a.seed0)
