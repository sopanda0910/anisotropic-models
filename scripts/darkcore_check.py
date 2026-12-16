"""Check that the BH profile of ln L is smooth (PLAN.md 2026-12-15): rebuild one bh mock and scan M_bh finely, alone and on an extended mass.
For each point the free-form fit is started (a) from the no-dark-mass solution, as in darkcore_run.Scan, and (b) from the neighbouring mass.
Usage: PYTHONPATH=. .venv/Scripts/python scripts/darkcore_check.py --seed 5022 --ext 0.02,0.5
"""

import os, sys, json, argparse, time
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
from gcdf import likelihood as LK  # noqa: E402
from gcdf.darkcore import Base, DarkCore  # noqa: E402
from gcdf.freeform import FreeForm, Fit  # noqa: E402
from freeform_run import load  # noqa: E402
from escaper_run import set_field, apply_h, strip_h, measure_h, stage1, model_at, scales  # noqa: E402
import darkcore_run as DR  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--seed", type=int)
ap.add_argument("--ext", default="")
a = ap.parse_args()
esc = json.load(open(os.path.join(ROOT, "data/interim/NGC6121_escaper_real_uneven.json")))
_, data, best = load()
P = data.params
data = set_field(data, *esc["field"][:2])
h, hbar = measure_h(data, verbose=False)
p = np.array(esc["B"]["p"])
data = apply_h(data, h, hbar, stars=False)
mb = scales(p, dict(best, s_los_g4=None, f_out_los=0.0, s_los=1.5, c_gaia=0.0, s_hst=1.1))
err = {k: v for k, v in mb.items() if k in LK.ERR_KEYS and k != "c_gaia"}
ff = FreeForm(DarkCore(Base(model_at(p)), [(0.01, 0.0)]), n=50, nR=100)
fr = Fit(ff, data, mb).fit_ref()
T = ff.table(np.ones(ff.K))
mk, _, _ = LK.mock_positions(
    T, data, mb["r0"], mb["v0"], mb["d"], fr["w"][0], np.exp(fr["x"][ff.K]), dict(err, s_hst=1.1), seed=a.seed
)
mk = strip_h(mk)
mk = apply_h(mk, *measure_h(mk, verbose=False))
t0 = time.time()
L1, pp, n, _ = stage1(mk, mb, [p], P)
b = scales(pp, mb)
sc = DR.Scan(mk, b, pp, P)
L0 = sc.null["lnL"]
e = tuple(float(x) for x in a.ext.split(",")) if a.ext else None
ext = [e] if e else []
print(f"seed {a.seed} ext {e}: null built in {time.time()-t0:.0f} s", flush=True)
y = sc.null["y"].copy()
xprev = None
for m in (0.0, 0.001, 0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175, 0.02):
    parts = tuple(([(m, 0.0)] if m else []) + ext)
    if not parts:
        print(f"  mb {m:.4f}: (a) {0.0:7.2f}", flush=True)
        xprev = sc.null["state"][1]["x"]
        continue
    keep = sc.x0
    ra = sc.run(parts, y.copy())
    sc.x0 = xprev
    rb = sc.run(parts, ra["y"].copy())
    sc.x0 = keep
    xprev = (rb if rb["lnL"] >= ra["lnL"] else ra)["state"][1]["x"]
    y = ra["y"].copy()
    print(
        f"  mb {m:.4f}: (a) {ra['lnL']-L0:7.2f}  (b) {rb['lnL']-L0:7.2f}  ok {ra['state'][1]['ok']}/{rb['state'][1]['ok']}  s_hst {ra['y'][2]:.3f}/{rb['y'][2]:.3f}",
        flush=True,
    )
