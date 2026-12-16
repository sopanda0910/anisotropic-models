"""Pre-flight check of the dark-mass pipeline on one fake cluster before any batch (PLAN.md 2026-12-15).
Runs darkcore_run.analyse with the fine BH grid, times it, then checks: (1) the BH profile has no dips (a fall then a rise of more than 0.2);
(2) the hill climb over extended masses finds the maximum: every extended mass is fitted at a few BH masses and the best is compared with the
profile; (3) the fits converged; (4) recovery: best BH mass and the 95% limit against the truth.
Usage: PYTHONPATH=. .venv/Scripts/python scripts/darkcore_preflight.py --truth bh --seed 9001
"""

import os, sys, json, argparse, time
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
from freeform_run import load  # noqa: E402
from escaper_run import set_field, measure_h  # noqa: E402
import darkcore_run as DR  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--truth")
ap.add_argument("--seed", type=int)
a = ap.parse_args()
DR.BH_GRID = DR.BH_FINE
esc = json.load(open(os.path.join(ROOT, "data/interim/NGC6121_escaper_real_uneven.json")))
_, data, best = load()
P = data.params
data = set_field(data, *esc["field"][:2])
h, hbar = measure_h(data, verbose=False)
p = np.array(esc["B"]["p"])
mb, draw = DR.mocks(a.truth, data, best, p, h, hbar)
mk = draw(a.seed)
r, sc, one = DR.analyse(mk, mb, p, P)
DR.show(f"{a.truth} {a.seed}", r)
L0 = sc.null["lnL"]
print(f"time {r['seconds']:.0f} s, {r['nfit']} fits, {r['seconds']/r['nfit']:.1f} s per fit")
pr = np.array(r["prof_bh"])
print("profile:", [(m, round(v, 2), e) for (m, v), (_, e) in zip(r["prof_bh"], r["ext_at"])])
d = np.diff(pr[:, 1])
dips = [
    (pr[i + 1, 0], round(-d[i], 2), round(d[i + 1], 2))
    for i in range(len(d) - 1)
    if d[i] < -0.2 and d[i + 1] > 0.2
]
print("(1) dips (mass, fall, rise):", dips or "none")
n0 = sc.nfit
worst = 0.0
for m in (0.0, 0.005, 0.01, 0.015):
    if m not in pr[:, 0]:
        continue
    ext = [None] + [(mu, x) for x in DR.A_GRID if x > 0 for mu in DR.MU_GRID]
    vals = []
    for e in ext:
        parts = ((m, 0.0),) * (m > 0) + ((e,) if e else ())
        vals.append(sc.null["lnL"] if not parts else sc.run(parts)["lnL"])
    v = dict(map(tuple, r["prof_bh"]))[m]
    full = max(vals) - L0
    worst = max(worst, full - v)
    print(
        f"(2) mb {m}: profile {v:.2f}, all {len(ext)} extended masses {full:.2f} at {ext[int(np.argmax(vals))]}, missed {full - v:.2f}",
        flush=True,
    )
print(f"(2) largest miss of the hill climb {worst:.2f} ({sc.nfit - n0} extra fits)")
print("(3) converged:", r["null"]["ok"], r["top"]["ok"])
print(
    f"(4) best {r['best']}, best BH {r['best_bh']} gain {r['gain_bh']:.2f}, 95% limit {r['limit']:.4f}, truth {DR.TRUTH[a.truth][0]}"
)
