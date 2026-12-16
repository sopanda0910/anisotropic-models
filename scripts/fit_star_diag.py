"""Diagnostic for per-star fits: where in radius / which component does a model gain?

Binned Gaia sigma_R, sigma_T (2D Gaussian + field mixture per ring, errors scaled by s), with
the per-star field model of gcdf.likelihood, overlaid with the projected dispersions of
fitted models. Also the per-ring log-likelihood difference between two fitted models.

Usage: PYTHONPATH=. .venv/Scripts/python scripts/fit_star_diag.py NGC288
  ... fit_star_diag.py NGC6121 --fitted --models '...' --tag v2
      residuals of finished fits with star counts (dispersion and counts against radius, HST and
      LOS included; nothing refitted): see fit_star_residuals.py
Output: figures/fitstar/<cluster>_diag.png, data/interim/<cluster>_fitstar_diag.csv
"""
import os
import sys
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
warnings.filterwarnings("ignore")
import gcdata
from gcdf.vdf import vdf_table, TABLE_NR, TABLE_NV
from gcdf import likelihood as LK
from fit_star import build

import json
if "--fitted" in sys.argv:
    import fit_star_residuals
    fit_star_residuals.main(sys.argv[1:])
    sys.exit()

name = sys.argv[1] if len(sys.argv) > 1 else "NGC288"
# models to compare: JSON list of [label, family, shape] (argv[2]); default: isotropic vs radial CL
MODELS = json.loads(sys.argv[2]) if len(sys.argv) > 2 else [
    ["isotropic g=2.5 W0=1.5", "king", dict(g=2.5, W0=1.5)],
    ["radial CL g=2.5 W0=1.5 ra=1 a=1", "cl", dict(g=2.5, W0=1.5, ra=1.0, alpha_out=1.0)]]
TAG = sys.argv[3] if len(sys.argv) > 3 else "diag"
FIG = os.path.join(ROOT, "figures", "fitstar")
os.makedirs(FIG, exist_ok=True)

data = LK.load_stars(name, positions=False, R_max_frac_rt=1.0)
g = data.sets["gaia"]
P = data.params
k_kms = 4.7405 * P["D"]
# ---- binned data, errors x s
edges = np.quantile(g["R"], np.linspace(0, 1, 11))
rows = []
for s in (1.0, 1.17):
    lf = LK.field_logpdf_gaia(g, s, 0.01)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (g["R"] >= lo) & (g["R"] < hi)
        C = g["C"][m] * s * s + np.array([0.01**2, 0, 0.01**2])
        r = gcdata.fit_pm_bin(g["u"][m, 0], g["u"][m, 1], C[:, 0], C[:, 1], C[:, 2], logLf=lf[m])
        rows.append(dict(s=s, R=np.median(g["R"][m]), **{k: r[k] for k in ("sR", "sT", "e_sR", "e_sT", "ratio", "e_ratio", "n")}))
bins = pd.DataFrame(rows)

# ---- models: refit scales (velocity-only) and per-star contributions
fits = []
for label, fam, par in MODELS:
    mdl = build(fam, par)
    T = vdf_table(mdl, nR=TABLE_NR, n=TABLE_NV, keep3=False)
    best, tot, parts = LK.fit_scales(T, data, starts=LK.MULTISTART)
    err = {k: best[k] for k in ("s_gaia", "s_hst", "s_los", "dv_los")}
    # per-star Gaia log-likelihood with per-cell eta (as in the fit)
    tot2, parts2, q = LK.loglike(T, data, best["r0"], best["v0"], best["d"], err, return_q=True)
    sc = best["s_gaia"]
    C = g["C"] * sc**2 + np.array([0.01**2, 0, 0.01**2])
    pc = LK.p_cluster_pm(T, g["R"] / best["r0"], g["u"], C, LK.K_PM * best["d"] / best["v0"])
    lf = LK.field_logpdf_gaia(g, sc, 0.01)
    _, eta, _ = LK._profile_eta(np.log(np.maximum(pc, 1e-300)), lf, g["cell"], g["n_cell"])
    e = eta[g["cell"]]
    lstar = np.log(e * pc + (1 - e) * np.exp(lf) + 1e-300)
    fits.append(dict(label=label, T=T, best=best, lstar=lstar, parts=parts))
    print(label, {k: round(float(v), 3) for k, v in best.items()}, {k: round(v, 2) for k, v in parts.items()}, flush=True)

fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
for s, mk in ((1.0, "o"), (1.17, "s")):
    b = bins[bins.s == s]
    ax[0].errorbar(b.R, b.sR, b.e_sR, fmt=mk, mfc="none" if s == 1 else None, color="C0", label=rf"data $\sigma_R$ (errors × {s})")
    ax[0].errorbar(b.R * 1.02, b.sT, b.e_sT, fmt=mk, mfc="none" if s == 1 else None, color="C3", label=rf"data $\sigma_T$ (errors × {s})")
    ax[1].errorbar(b.R, b.ratio, b.e_ratio, fmt=mk, mfc="none" if s == 1 else None, color="k", label=f"data (errors × {s})")
for i, f in enumerate(fits):
    T, b = f["T"], f["best"]
    R = T.R * b["r0"]
    conv = b["v0"] / (LK.K_PM * b["d"])
    ls = "-" if i == 0 else "--"
    ax[0].plot(R, np.sqrt(T.mom["sR2"]) * conv, ls, color="C0", label=rf"{f['label']}, $\sigma_R$")
    ax[0].plot(R, np.sqrt(T.mom["sT2"]) * conv, ls, color="C3", label=rf"{f['label']}, $\sigma_T$")
    ax[1].plot(R, np.sqrt(T.mom["sT2"] / T.mom["sR2"]), ls, color="k", label=f["label"])
# per-ring likelihood gain of model 2 over model 1
dl = fits[1]["lstar"] - fits[0]["lstar"]
gain = [dl[(g["R"] >= lo) & (g["R"] < hi)].sum() for lo, hi in zip(edges[:-1], edges[1:])]
Rm = [np.median(g["R"][(g["R"] >= lo) & (g["R"] < hi)]) for lo, hi in zip(edges[:-1], edges[1:])]
ax[2].bar(range(len(gain)), gain)
ax[2].set_xticks(range(len(gain)), [f"{r:.1f}" for r in Rm], rotation=45)
ax[2].set_xlabel("median projected radius of the ring [arcmin]")
ax[2].set_ylabel(f"gain in ln L: {fits[1]['label']} over {fits[0]['label']}")
for a in ax[:2]:
    a.set_xscale("log")
    a.set_xlabel("projected radius R [arcmin]")
    a.legend(fontsize=6)
ax[0].set_ylabel("proper-motion dispersion [mas/yr]")
ax[1].set_ylabel(r"$\sigma_T/\sigma_R$  (> 1 tangential)")
ax[1].axhline(1, color="0.7")
fig.suptitle(f"{P['display']}: where does the preferred model gain? Gaia rings against the two fitted models")
fig.tight_layout()
fig.savefig(os.path.join(FIG, f"{P['gaia_name']}_{TAG}.png"), dpi=120)
pd.DataFrame(dict(R_ring=Rm, gain=gain)).to_csv(os.path.join(ROOT, "data", "interim", f"{P['gaia_name']}_fitstar_{TAG}.csv"), index=False)
print(bins.round(4).to_string())
print("ring gains", np.round(gain, 2))
