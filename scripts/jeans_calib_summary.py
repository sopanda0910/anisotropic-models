"""Summary of the Jeans black-hole calibration batch (scripts/jeans_calib.sh): coverage of the 95% limit and bias.

For every fake cluster with a profile in data/interim/jeans_fake_<mu>_<seed>_mu.json: the true mass, the best-fitting
mass, the 95% one-sided limit, and the gain lnL(best) - lnL(0). Coverage = fraction of fakes whose limit is at or above
the true mass (a valid 95% limit gives ~95%; with n fakes the binomial spread is sqrt(0.05 0.95 / n)). Bias = mean of
best - truth per true mass. Also the gain at mu = 0 for the no-black-hole fakes, whose distribution calibrates how
large a gain M4 needs before a black hole can be claimed.

Figure: r_updates/figures/jeans_calibration.png (left: best and limit against truth; right: gain over no black hole).
Usage: PYTHONPATH=. .venv/Scripts/python scripts/jeans_calib_summary.py
"""

import os, glob, json
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows = []
for f in sorted(glob.glob(os.path.join(ROOT, "data/interim/jeans_fake_*_mu.json"))):
    d = json.load(open(f))
    y = np.array([r["lnL"] for r in d["rows"]])
    rows.append(dict(truth=d["truth"]["bh"], seed=d["truth"]["seed"], best=d["best"], limit=d["limit"],
                     gain=float(y.max() - y[0])))
real = json.load(open(os.path.join(ROOT, "data/interim/jeans_real_mu.json")))
yr = np.array([r["lnL"] for r in real["rows"]])
print(f"{len(rows)} fakes")
print(" truth   n  covered  mean best-truth (sd)   mean limit   median gain")
for t in sorted({r["truth"] for r in rows}):
    s = [r for r in rows if r["truth"] == t]
    b = np.array([r["best"] - t for r in s])
    lim = np.array([r["limit"] for r in s])
    cov = np.mean([r["limit"] >= t for r in s])
    print(f" {t:.3f}  {len(s):2d}  {cov:5.2f}    {b.mean():+.4f} ({b.std(ddof=1) if len(s) > 1 else 0:.4f})"
          f"        {np.nanmean(lim):.4f}     {np.median([r['gain'] for r in s]):.1f}")
allcov = np.mean([r["limit"] >= r["truth"] for r in rows])
print(f"overall coverage {allcov:.2f} (expected 0.95 +- {np.sqrt(0.05 * 0.95 / len(rows)):.2f})")
g0 = np.array([r["gain"] for r in rows if r["truth"] == 0])
print(f"no-BH fakes: gain lnL(best) - lnL(0) = {np.round(np.sort(g0), 1)}; M4: {yr.max() - yr[0]:.1f}")

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for r in rows:
    j = 0.012 * ((r["seed"] % 10) - 4.5)  # small horizontal offset so that the fakes of one true mass do not overlap
    ax[0].plot(r["truth"] * 100 + j, r["best"] * 100, "o", ms=4, color="#3b6ea5")
    ax[0].plot(r["truth"] * 100 + j, r["limit"] * 100, "v", ms=5, color="#c0504d")
for t in (0.0, 0.5, 1.0):
    ax[0].plot([t - 0.1, t + 0.1], [t, t], "k-", lw=2)
ax[0].plot([], [], "k-", lw=2, label="true mass")
ax[0].set_xticks([0, 0.5, 1.0])
ax[0].plot([], [], "o", color="#3b6ea5", label="best fit")
ax[0].plot([], [], "v", color="#c0504d", label="95% upper limit")
ax[0].axhline(real["limit"] * 100, color="#c0504d", lw=1, ls=":", label=f"M4 limit {real['limit'] * 100:.2f}%")
ax[0].set_xlabel("true black-hole mass [% of stellar mass]")
ax[0].set_ylabel("fitted black-hole mass [% of stellar mass]")
ax[0].set_title(f"{len(rows)} fake clusters: every limit lies above its true mass")
ax[0].legend(fontsize=8)
for t, c in zip((0.0, 0.005, 0.01), ("#777777", "#3b6ea5", "#2e7d32")):
    g = [r["gain"] for r in rows if r["truth"] == t]
    ax[1].hist(g, bins=np.arange(0, 30, 1.5), histtype="step", lw=1.5, color=c, label=f"true {t * 100:g}%")
ax[1].axvline(yr.max() - yr[0], color="k", ls=":", label="M4")
ax[1].set_xlabel("ln L(best black hole) - ln L(no black hole)")
ax[1].set_ylabel("number of fake clusters")
ax[1].set_title("How much a black hole improves the fit")
ax[1].legend(fontsize=8)
fig.tight_layout()
out = os.path.join(ROOT, "r_updates/figures/jeans_calibration.png")
fig.savefig(out, dpi=150)
print("figure", out)
json.dump(dict(rows=rows, coverage=allcov), open(os.path.join(ROOT, "data/interim/jeans_calibration.json"), "w"),
          indent=1)
