"""Summary of the dark-mass tests of the Jeans model (PLAN.md 2026-12-17, queue scripts/jeans_queue.sh).

1. Remnant-cluster fakes (no black hole; extended dark mass of 1.2% of the stars, Plummer scale 0.1' or 0.5'):
   fitted as a black hole only (profile in mu) and as an extended dark mass with free scale (profile in mu_d).
   Questions: does a remnant cluster pose as a black hole? Can the two be told apart (lnL_ext - lnL_bh)?
2. Dark matter at large radius (Plummer scale fixed at 30'): no-dark-matter fakes (false detections, limits) and
   fakes with 30% of the stellar mass in dark matter (is the limit above the truth?).
3. M4: the same comparisons, and its dark-matter limits at scales 10', 30', 100', with all stars and with only the
   stars inside 15' (scripts/jeans_cut.py; outside ~0.7 of M4's Jacobi radius at pericentre the stars are tidally
   heated or unbound, THEORY §24.2).
4. Calibration of the limit inside 15': fakes cut at 15' (11 without dark matter, 5 with 20% of M* at scale 10').

Dark-matter amounts are also given as the dark mass inside 15', M_d(<15') = mu_d 15^3 / (15^2 + a^2)^(3/2) (Plummer),
which is what the data inside 15' constrain, whatever the scale a.
M4's free-scale extended-mass profile (jeans_real_mu_d.json) is the first-round run (data/interim/jeans_v1/): without a
black hole the cusp changes do not enter, and its mu = 0 likelihood equals the current one to every digit.

The 95% limit is where the profile falls 1.353 below its maximum (jeans_fit.limit).
Figure: r_updates/figures/jeans_dark_tests.png.  Usage: PYTHONPATH=. .venv/Scripts/python scripts/jeans_dark_summary.py
"""

import os, glob, json
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
I = os.path.join(ROOT, "data/interim")


R_CUT = 15.0


def inside(mu_d, a):
    """Dark mass inside R_CUT [fraction of M*] of a Plummer sphere of total mass mu_d and scale a [arcmin]."""
    return mu_d * R_CUT**3 / (R_CUT**2 + a**2) ** 1.5


def load(tag, which):
    """(profile rows, best, limit, lnL max, gain over the first grid point) or None if not run."""
    f = os.path.join(I, f"jeans_{tag}_{which}.json")
    if not os.path.exists(f):
        return None
    d = json.load(open(f))
    y = np.array([r["lnL"] for r in d["rows"]])
    return dict(x=np.array([r["x"] for r in d["rows"]]), y=y, best=d["best"], limit=d["limit"], top=float(y.max()),
                gain=float(y.max() - y[0]), truth=d["truth"])


out = {}
print("1. Remnant-cluster fakes (truth: no black hole, extended 1.2% of M*)")
print("   scale  seed   BH-only: best  limit  gain   | extended: best  limit  gain | lnL_ext - lnL_bh")
rem = []
for f in sorted(glob.glob(os.path.join(I, "jeans_dark_0.012_*_mu.json"))):
    tag = os.path.basename(f)[6:-8]
    b, e = load(tag, "mu"), load(tag, "mu_d")
    if b is None or e is None:
        continue
    t = b["truth"]
    rem.append(dict(a=t["a_d"], seed=t["seed"], bh_best=b["best"], bh_limit=b["limit"], bh_gain=b["gain"],
                    ext_best=e["best"], ext_limit=e["limit"], ext_gain=e["gain"], d_ext_bh=e["top"] - b["top"]))
    r = rem[-1]
    print(f"   {r['a']:4.1f}'  {r['seed']}   {r['bh_best']:.4f} {r['bh_limit']:.4f} {r['bh_gain']:5.1f}   |"
          f"   {r['ext_best']:.3f} {r['ext_limit']:.3f} {r['ext_gain']:5.1f} |  {r['d_ext_bh']:+.1f}")
out["remnant_fakes"] = rem
b, e = load("real", "mu"), load("real", "mu_d")
if b and e:
    out["M4_bh_vs_ext"] = dict(bh_best=b["best"], bh_limit=b["limit"], bh_gain=b["gain"], ext_best=e["best"],
                               ext_limit=e["limit"], ext_gain=e["gain"], d_ext_bh=e["top"] - b["top"])
    print(f"   M4:          {b['best']:.4f} {b['limit']:.4f} {b['gain']:5.1f}   |   {e['best']:.3f} {e['limit']:.3f}"
          f" {e['gain']:5.1f} |  {e['top'] - b['top']:+.1f}")

print("\n2. Dark matter, Plummer scale 30'")
dm0 = [load(os.path.basename(f)[6:-14], "mu_d_a30") for f in sorted(glob.glob(os.path.join(I, "jeans_fake_0.0_*_mu_d_a30.json")))]
dm0 = [d for d in dm0 if d]
if dm0:
    lim0 = np.array([d["limit"] for d in dm0])
    g0 = np.array([d["gain"] for d in dm0])
    print(f"   {len(dm0)} fakes without dark matter: limits {np.round(np.sort(lim0), 3)}; gains {np.round(np.sort(g0), 1)}")
    out["dm_none"] = dict(limits=lim0.tolist(), gains=g0.tolist())
dm1 = [load(os.path.basename(f)[6:-14], "mu_d_a30") for f in sorted(glob.glob(os.path.join(I, "jeans_dark_0.3_*_mu_d_a30.json")))]
dm1 = [d for d in dm1 if d]
if dm1:
    print(f"   {len(dm1)} fakes with 30% dark matter: best {[d['best'] for d in dm1]}, limits "
          f"{[round(d['limit'], 3) for d in dm1]}, covered {sum(d['limit'] >= 0.3 for d in dm1)}/{len(dm1)}")
    out["dm_30pct"] = [dict(best=d["best"], limit=d["limit"], gain=d["gain"]) for d in dm1]
print("\n3. M4 dark matter limits (fraction of the stellar mass; in brackets the dark mass inside 15')")
real, cut = {}, {}
for a in (10, 30, 100):
    for store, tag, lab in ((real, "real", "all stars"), (cut, "real_r15", "R < 15'  ")):
        d = load(tag, f"mu_d_a{a}")
        if d:
            store[a] = d
            print(f"   scale {a:3d}', {lab}: best {d['best']:.3f}, 95% upper limit {d['limit']:.3f} "
                  f"[{inside(d['limit'], a):.3f}], gain {d['gain']:.1f}")
out["M4_dm"] = {a: dict(best=d["best"], limit=d["limit"], gain=d["gain"]) for a, d in real.items()}
out["M4_dm_r15"] = {a: dict(best=d["best"], limit=d["limit"], gain=d["gain"], limit_inside_15=inside(d["limit"], a))
                    for a, d in cut.items()}
bc = load("real_r15", "mu")
if bc:
    out["M4_bh_r15"] = dict(best=bc["best"], limit=bc["limit"], gain=bc["gain"])
    print(f"   black hole with R < 15': best {bc['best']:.4f}, limit {bc['limit']:.4f}, gain {bc['gain']:.1f}")

print("\n4. Calibration inside 15' (scale 10')")
cal = []
for f in sorted(glob.glob(os.path.join(I, "jeans_*_r15_mu_d_a10.json"))):
    tag = os.path.basename(f)[6:-14]
    if tag.startswith("real"):
        continue
    d = load(tag, "mu_d_a10")
    tr = d["truth"].get("mu_d", 0.0) if d["truth"] else 0.0
    cal.append(dict(tag=tag, truth=tr, best=d["best"], limit=d["limit"], gain=d["gain"]))
for tr in sorted({c["truth"] for c in cal}):
    s_ = [c for c in cal if c["truth"] == tr]
    print(f"   truth {tr:.2f}: n {len(s_)}, covered {sum(c['limit'] >= tr for c in s_)}/{len(s_)}, best "
          f"{[c['best'] for c in s_]}, limits {[round(c['limit'], 3) for c in s_]}, gains {[round(c['gain'], 1) for c in s_]}")
out["calibration_r15_a10"] = cal
json.dump(out, open(os.path.join(I, "jeans_dark_tests.json"), "w"), indent=1)

# Figure. Left: remnant fakes and M4 (can a black hole be told from an extended mass?). Middle: M4 dark-matter
# profiles, all stars (dashed) and stars inside 15' only (solid), against the dark mass inside 15'. Right: calibration
# of the limit inside 15' on fakes.
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
for a, c in ((0.1, "#3b6ea5"), (0.5, "#2e7d32")):
    s_ = [r for r in rem if abs(r["a"] - a) < 1e-9]
    ax[0].plot([r["bh_gain"] for r in s_], [r["d_ext_bh"] for r in s_], "o", color=c,
               label=f"fakes: no black hole, remnants 1.2% of M* (scale {a}')")
if "M4_bh_vs_ext" in out:
    m = out["M4_bh_vs_ext"]
    ax[0].plot(m["bh_gain"], m["d_ext_bh"], "*", ms=14, color="#c0504d", label="M4")
ax[0].axhline(0, color="k", lw=0.8)
ax[0].axhline(1.0, color="0.5", lw=0.8, ls=":", label="AIC break-even for one extra parameter")
ax[0].set_xlabel("ln L(best black hole) - ln L(no central mass)")
ax[0].set_ylabel("ln L(best extended mass) - ln L(best black hole)")
ax[0].set_title("(a) Remnant cluster or black hole?")
ax[0].legend(fontsize=7.5, loc="lower right")
for a, c in ((10, "#3b6ea5"), (30, "#2e7d32"), (100, "#777777")):
    for store, ls, lab in ((real, "--", "all stars"), (cut, "-", "stars inside 15'")):
        if a in store:
            d = store[a]
            ax[1].plot(100 * inside(d["x"], a), d["y"] - d["y"][0], ls, color=c, marker="o", ms=2.5, lw=1.3,
                       label=f"scale {a}', {lab}")
ax[1].set_xlim(0, 40)
ax[1].set_ylim(-10, 20)
ax[1].axhline(0, color="k", lw=0.8)
ax[1].set_xlabel("dark mass inside 15' [% of stellar mass]")
ax[1].set_ylabel("ln L - ln L(no dark matter)")
ax[1].set_title("(b) M4: the dark-matter signal comes from R > 15'")
ax[1].legend(fontsize=7.5, loc="upper right", ncol=1)
for tr, c in ((0.0, "0.35"), (0.2, "#2e7d32")):
    s_ = [x for x in cal if x["truth"] == tr]
    xs = tr * 100 * inside(1, 10) + np.linspace(-0.6, 0.6, max(len(s_), 1))[: len(s_)]
    ax[2].plot(xs, [100 * inside(x["best"], 10) for x in s_], "o", color="#3b6ea5", ms=5,
               label="best fit" if tr == 0 else None)
    ax[2].plot(xs, [100 * inside(x["limit"], 10) for x in s_], "v", color="#c0504d", ms=6,
               label="95% upper limit" if tr == 0 else None)
    ax[2].plot([tr * 100 * inside(1, 10) - 1, tr * 100 * inside(1, 10) + 1], [tr * 100 * inside(1, 10)] * 2, "k-",
               lw=2, label="true value" if tr == 0 else None)
if 10 in cut:
    ax[2].axhline(100 * inside(cut[10]["limit"], 10), color="#c0504d", ls=":", label="M4 limit, R < 15'")
ax[2].set_xlabel("true dark mass inside 15' [% of stellar mass]")
ax[2].set_ylabel("fitted dark mass inside 15' [% of stellar mass]")
ax[2].set_title("(c) Fakes cut at 15': is the limit above the truth?")
ax[2].legend(fontsize=7.5, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(ROOT, "r_updates/figures/jeans_dark_tests.png"), dpi=140)
print("figure r_updates/figures/jeans_dark_tests.png")
