"""The 104 fake clusters of the dark-mass test (criteria: PLAN.md 2026-12-15, FULL RERUN), 4 at a time, one file per cluster.
Restart after an interruption with the same command: finished clusters are skipped. Black-hole clusters run first; at the 5th limit below 1%
C3 (36 of 40) can no longer pass and the batch stops.
Usage: NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 PYTHONPATH=. .venv/Scripts/python -u scripts/darkcore_batch.py [--workers 4] [--tally] [--hst]
--hst: instead, the 40 clusters without dark mass and with bad HST errors (PLAN.md 2026-12-15, BAD HST ERRORS).
"""

import os
import sys
import json
import time
import argparse
from multiprocessing import Pool
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
OUT = os.path.join(ROOT, "data/interim/NGC6121_dark3")
TASKS = (
    [("bh", s) for s in range(15000, 15040)]
    + [("none", s) for s in range(11000, 11040)]
    + [("core", s) for s in range(13000, 13012)]
    + [("hsterr", s) for s in range(12000, 12012)]
)
HST = [(k, s0 + i) for i in range(20) for k, s0 in (("hst155", 16000), ("hstrise", 17000))]
fn = lambda t: os.path.join(OUT, f"{t[0]}_fine_{t[1]}.json")
W = {}


def start():
    """Worker set-up: load M4 and the fitted escaper model once per process."""
    from freeform_run import load
    from escaper_run import set_field, measure_h
    import darkcore_run as DR

    DR.BH_GRID = DR.BH_FINE
    esc = json.load(open(os.path.join(ROOT, "data/interim/NGC6121_escaper_real_uneven.json")))
    _, data, best = load()
    data = set_field(data, *esc["field"][:2])
    h, hbar = measure_h(data, verbose=False)
    W.update(DR=DR, data=data, best=best, h=h, hbar=hbar, p=np.array(esc["B"]["p"]), P=data.params, draw={})


def one(t):
    """Draw and analyse one fake cluster t = (kind, seed); written to a temporary file first, so a crash leaves no half file."""
    DR = W["DR"]
    if t[0] not in W["draw"]:
        W["draw"][t[0]] = DR.mocks(t[0], W["data"], W["best"], W["p"], W["h"], W["hbar"])
    mb, draw = W["draw"][t[0]]
    r, _, _ = DR.analyse(draw(t[1]), mb, W["p"], W["P"])
    r["seed"] = t[1]
    json.dump(r, open(fn(t) + ".tmp", "w"))
    os.replace(fn(t) + ".tmp", fn(t))
    DR.show(f"{t[0]} {t[1]}", r)
    return t, r["limit"]


def tally():
    """C1-C4 exactly as set in PLAN.md"""
    R = {
        k: [json.load(open(fn(t))) for t in TASKS if t[0] == k and os.path.exists(fn(t))]
        for k in ("none", "hsterr", "core", "bh")
    }
    g = {k: np.array([r["gain"] for r in v]) for k, v in R.items()}
    lim = np.array([r["limit"] for r in R["bh"]])
    print({k: len(v) for k, v in R.items()})
    print(
        f"C3 limit >= 1%: {(lim >= 0.01).sum()} of {len(lim)} (needs 36 of 40); misses",
        [(r["seed"], round(r["limit"], 4)) for r in R["bh"] if r["limit"] < 0.01],
    )
    if len(g["none"]):
        G = np.percentile(g["none"], 95)
        print(
            f"C1 G95 {G:.3f}; hsterr above: {(g['hsterr'] > G).sum()} of {len(g['hsterr'])} (at most 3 of 12)"
        )
        print(
            f"C2 above G95: core {(g['core'] > G).sum()} of {len(g['core'])} (needs 9 of 12), bh {(g['bh'] > G).sum()} of {len(g['bh'])} (needs 30 of 40)"
        )
    D = {k: np.array([r["gain_ext"] - r["gain_bh"] for r in R[k]]) for k in ("core", "bh")}
    if len(D["core"]) and len(D["bh"]):
        q = np.percentile(D["bh"], 95)
        print(
            f"C4 95th percentile of D in bh {q:.2f}; core above: {(D['core'] > q).sum()} of {len(D['core'])} (needs 11 of 12)"
        )
    for k, v in R.items():
        if v:
            print(
                f"{k}: median limit {np.median([r['limit'] for r in v]):.4f}, gains {g[k].min():.1f} to {g[k].max():.1f}, mean time {np.mean([r['seconds'] for r in v]):.0f} s"
            )


def tally_hst():
    """Summary of the fakes with wrong HST errors: how often they gain as much as M4."""
    m4 = json.load(open(os.path.join(ROOT, "data/interim/NGC6121_dark_real_fine.json")))
    G = m4["gain"]
    for k in ("hst155", "hstrise"):
        v = [json.load(open(fn(t))) for t in HST if t[0] == k and os.path.exists(fn(t))]
        if v:
            g = np.array([r["gain"] for r in v])
            s = np.array([r["null"]["s_hst"] for r in v])
            q = np.array([r["null"]["rings"][0][2] for r in v])
            n = len(g)
            print(
                f"{k}: n {n}, gain >= M4 ({G:.1f}): {(g >= G).sum()}, p = {(1 + (g >= G).sum()) / (1 + n):.3f}; gains median {np.median(g):.1f}, max {g.max():.1f}; above G95 0.698: {(g > 0.698).sum()}"
            )
            print(
                f"   s_hst without mass {s.mean():.2f} ({s.min():.2f}-{s.max():.2f}), M4 {m4['null']['s_hst']:.2f}; innermost HST ring without mass {q.mean():.3f} +- {q.std(ddof=1) if n > 1 else 0:.3f}, M4 {m4['null']['rings'][0][2]:.3f}"
            )
            print("   best (mu, a):", [tuple(r["best"]) for r in v])
            print(
                f"   not converged: {sum(not (r['null']['ok'] and r['top']['ok']) for r in v)}; mean time {np.mean([r['seconds'] for r in v]):.0f} s"
            )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--tally", action="store_true")
    ap.add_argument("--hst", action="store_true")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    if a.hst:
        TASKS = HST
    if not a.tally:
        todo = [t for t in TASKS if not os.path.exists(fn(t))]
        t0 = time.time()
        miss = sum(
            json.load(open(fn(t)))["limit"] < 0.01 for t in TASKS if t[0] == "bh" and os.path.exists(fn(t))
        )
        print(f"{len(todo)} to do, {miss} misses so far", flush=True)
        if miss < 5 and todo:
            with Pool(a.workers, start) as P:
                for i, (t, lim) in enumerate(P.imap_unordered(one, todo)):
                    miss += t[0] == "bh" and lim < 0.01
                    print(
                        f"[{i + 1}/{len(todo)}, {(time.time() - t0) / 60:.0f} min, {miss} misses]", flush=True
                    )
                    if miss >= 5:
                        print("STOP: C3 can no longer pass", flush=True)
                        P.terminate()
                        break
    tally_hst() if a.hst else tally()
