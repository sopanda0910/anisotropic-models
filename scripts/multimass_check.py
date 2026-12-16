"""Does mass segregation remove the PM-vs-LOS (distance) tension? Single- vs multi-mass.

For a cluster, fit binned profiles (Gaia, HST bright, HST faint, LOS) with
  (a) single-mass King + tanh rotation, every tracer the same;
  (b) multi-mass King (LIMEPY conventions, delta = 1/2, PDMF from gcdf.massfunction) +
      the same tanh rotation applied to each component; each observed sample uses the
      component(s) at its own mean stellar mass (gcdf.massfunction.tracer_masses),
      interpolated in log m between the two nearest components.
Free scales (r0, v0, d) with the catalogue distance prior. Reports fitted distance and
chi^2 by dataset. Output: data/interim/<cluster>_multimass_check.csv,
figures/observe/<cluster>_multimass_check.png.

Usage: PYTHONPATH=. .venv/Scripts/python scripts/multimass_check.py NGC104 [W0 list]
"""
import os
import sys
import time
import copy
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")
from gcdf.df import f1_lowered_isothermal, h_isotropic
from gcdf.selfconsistent import solve_mode2
from gcdf.multimass import solve_multimass
from gcdf.massfunction import present_day_mf, tracer_masses
from gcdf.rotation import RotatingDF
from gcdf.observe import ShapeCurves, load_profiles, fit_scales, predict

name = sys.argv[1] if len(sys.argv) > 1 else "NGC104"
W0s_single = [7.0, 8.5, 10.0]
W0s_multi = [float(w) for w in (sys.argv[2].split(",") if len(sys.argv) > 2 else ["5", "6", "7", "8"])]
ROT = [(1.0, 2.0)] if name in ("NGC104", "NGC_104", "NGC5904", "NGC7078", "NGC5139") else [(0.0, 1.0)]
INCLS = [35.0, 50.0] if ROT[0][0] > 0 else [90.0]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "figures", "observe")
os.makedirs(FIG, exist_ok=True)
data = load_profiles(name, include_faint=True)
par = data["params"]
tm = tracer_masses(name)
tracers = sorted({s["tracer"] for s in data["sets"]})
print(f"{par['display']}: tracers {tm}", flush=True)
print("datasets: " + ", ".join(f"{s['label']} ({len(s['R'])})" for s in data["sets"]), flush=True)
f1K = f1_lowered_isothermal(1)


def interp_curves(ca, cb, w):
    """Curves at weight w between ca (w=0) and cb (w=1): linear in every attribute."""
    c = copy.copy(ca)
    for k in ("sig_R", "sig_T", "vT", "vR", "sig_los", "A_los", "sig_pmR_tot", "sig_pmT_tot", "sig_los_tot", "Sigma"):
        setattr(c, k, (1 - w) * getattr(ca, k) + w * getattr(cb, k))
    return c


def curves_for_mass(mm, m, rot_args, incl, R):
    """Projected profiles of a tracer of stellar mass m [M_sun] in the multi-mass model mm.

    Interpolates in ln m between the two nearest mass components; rot_args = (kappa, L0) adds the same
    rotation law to each component, seen at inclination incl [deg].
    """
    lm = np.log(mm.mj)
    order = np.argsort(lm)
    x = np.log(m)
    k = int(np.clip(np.searchsorted(lm[order], x), 1, len(order) - 1))
    ja, jb = order[k - 1], order[k]
    w = float(np.clip((x - lm[ja]) / (lm[jb] - lm[ja]), 0, 1))
    out = []
    for j in (ja, jb):
        comp = mm.component(j)
        rot = RotatingDF(comp.df, rot_args[0], L0=rot_args[1]) if rot_args[0] > 0 else None
        out.append(ShapeCurves(comp, rot, incl if rot is not None else None, R=R))
    return interp_curves(out[0], out[1], w)


rows, keep = [], {}
mj, Mj, kind = present_day_mf()
for label, W0s in (("single", W0s_single), ("multi", W0s_multi)):
    for W0 in W0s:
        t = time.time()
        if label == "single":
            m = solve_mode2(f1K, h_isotropic(), W0)
        else:
            m = solve_multimass(mj, Mj, W0, x_max=14.0)
        R = np.geomspace(m.r[1] * 10, m.r_t * 0.9, 40)
        for rot_args in ROT:
            for inc in INCLS:
                if label == "single":
                    rot = RotatingDF(m.df, rot_args[0], L0=rot_args[1]) if rot_args[0] > 0 else None
                    c = ShapeCurves(m, rot, inc if rot is not None else None, R=R)
                    curves = {tr: c for tr in tracers}
                else:
                    curves = {tr: curves_for_mass(m, tm.get(tr, 0.8), rot_args, inc, R) for tr in tracers}
                sc, c2, parts, n = fit_scales(curves, data)
                rows.append(dict(model=label, W0=W0, incl=inc, chi2=c2, n=n, d=sc.d, r0=sc.r0, v0=sc.v0,
                                 **{f"chi2[{k}]": v[0] for k, v in parts.items()}))
                keep[(label, W0, inc)] = (curves, sc)
        best = min((r for r in rows if r["model"] == label and r["W0"] == W0), key=lambda r: r["chi2"])
        print(f"  {label:6s} W0={W0:4.1f}: chi2={best['chi2']:8.1f}/{best['n']}  d={best['d']:.3f} kpc  ({time.time() - t:.0f}s)", flush=True)

df = pd.DataFrame(rows).sort_values("chi2")
df.to_csv(os.path.join(ROOT, "data", "interim", f"{par['gaia_name']}_multimass_check.csv"), index=False)
best = df.groupby("model").head(1)
print(f"\nCatalogue distance {par['D']} +- {par['eD']} kpc")
print(best[["model", "W0", "incl", "chi2", "n", "d", "r0", "v0"]].to_string(index=False))
print(best[[c for c in df.columns if c.startswith("chi2[")] + ["model"]].T.to_string())

fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
Rp = np.geomspace(0.05, 0.5 * par["rt_arcmin"], 200)
for _, r in best.iterrows():
    curves, sc = keep[(r["model"], r["W0"], r["incl"])]
    for tr, ls in (("hst_bright", "-"), ("hst_faint", "--"), ("los", ":")):
        if tr in curves:
            unit = "kms" if tr == "los" else "masyr"
            key = "sig_los" if tr == "los" else "sig_R"
            a = ax[2] if tr == "los" else ax[0]
            a.plot(Rp, predict(curves[tr], sc, Rp, key, unit), ls=ls,
                   label=f"{r['model']}-mass King, W0 = {r['W0']:g}, {tr.replace('_', ' ').replace('hst', 'HST').replace('los', 'line of sight')}")
    for tr, ls in (("gaia", "-"),):
        ax[1].plot(Rp, predict(curves[tr], sc, Rp, "sig_R", "masyr"), ls=ls, label=f"{r['model']}-mass King, W0 = {r['W0']:g}")
for s in data["sets"]:
    if s["key"] == "sig_R":
        a = ax[1] if s["tracer"] == "gaia" else ax[0]
        a.errorbar(s["R"], s["value"], s["err"], fmt="o" if "faint" not in s["label"] else "s", ms=3,
                   mfc="none" if "faint" in s["label"] else None, color="k", label=s["label"])
    if s["key"] == "sig_los":
        ax[2].errorbar(s["R"], s["value"], s["err"], fmt="D", ms=3, color="k", label=s["label"])
for a, yl in zip(ax, [r"HST radial dispersion $\sigma_R$ [mas/yr]", r"Gaia radial dispersion $\sigma_R$ [mas/yr]", r"line-of-sight dispersion $\sigma_{\rm los}$ [km/s]"]):
    a.set_xscale("log")
    a.set_xlabel("projected radius R [arcmin]")
    a.set_ylabel(yl)
    a.legend(fontsize=6)
fig.suptitle(f"{par['display']}: does mass segregation reconcile proper motions and line-of-sight velocities? Best King models with one or many stellar masses")
fig.tight_layout()
fig.savefig(os.path.join(FIG, f"{par['gaia_name']}_multimass_check.png"), dpi=120)
