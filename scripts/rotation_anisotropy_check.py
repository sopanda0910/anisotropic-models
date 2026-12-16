"""Which rotating families can reproduce a cluster's sigma_T/sigma_R about the mean AND the
total tangential second moment? (PLAN item: rotation-dispersion consistency; THEORY §12.1)

For each shape model (family x W0 x rotation parameters x inclination) the binned profiles
are fitted with free scales (r0, v0, d; distance prior) via gcdf.observe.fit_scales.
Output: figures/observe/<cluster>_rotation_families.png, a chi^2 table in
data/interim/<cluster>_rotation_families.csv, and the best model per family.

Usage: PYTHONPATH=. .venv/Scripts/python scripts/rotation_anisotropy_check.py NGC104
"""

import os
import sys
import time
import warnings
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")
from gcdf.df import f1_lowered_isothermal, h_isotropic, h_cuddeford_louis, alpha_step
from gcdf.selfconsistent import solve_mode2
from gcdf.rotation import (
    RotatingDF,
    GeneralRotatingDF,
    h_rigid_rotator_king,
    u_differential,
    h_orientation_average,
    differential_rotator_king,
)
from gcdf.axisym import AxisymTable
from gcdf.observe import ShapeCurves, make_table, load_profiles, fit_scales, predict

name = sys.argv[1] if len(sys.argv) > 1 else "NGC104"
W0s = [float(w) for w in (sys.argv[2].split(",") if len(sys.argv) > 2 else ["7", "8.5", "10"])]
INCLS = [20.0, 35.0, 50.0, 70.0]
f1K = f1_lowered_isothermal(1)
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "figures", "observe")
os.makedirs(FIG, exist_ok=True)
data = load_profiles(name)
par = data["params"]
print(
    f"{par['display']}: datasets " + ", ".join(f"{s['label']} ({len(s['R'])})" for s in data["sets"]),
    flush=True,
)


def h_mult(h1, h2):
    return lambda E, L: h1(E, L) * h2(E, L)


def rigid(model, omega, h_extra=None):
    """f = f1(E - omega Lz) [* h_extra(E, L)] for E < E_max (orientation average = model.df)."""
    f1, E_max = model.df.f1, model.df.E_max

    def f_full(E, L, Lz):
        E = np.asarray(E, float)
        f = np.where(E < E_max, f1(np.minimum(E - omega * np.asarray(Lz, float), E_max)), 0.0)
        return f if h_extra is None else f * h_extra(E, L)

    return GeneralRotatingDF(f_full, model.df)


CL_RAD = h_cuddeford_louis(3.0, alpha_step(0.0, 0.6, 1.0))
CL_TAN = h_cuddeford_louis(3.0, alpha_step(0.0, -0.5, 1.0))


def make_specs(W0, rhK):
    """(family, label, h for solve_mode2, rotation builder(model) -> rot). Differential
    rotators: u(Lz) = omega Lz/(1 + (Lz/L1)^2) with peak shift u_max = omega L1/2 [sigma^2]
    and L1 = lam * r_h(King at this W0) [units r0 sigma]."""
    specs = []
    for L0 in [0.5, 2.0]:
        specs.append(
            ("King + tanh(Lz/L0)", f"L0={L0}", h_isotropic(), lambda m, L0=L0: RotatingDF(m.df, 1.0, L0=L0))
        )
    specs.append(("CL radial + tanh", "L0=0.5", CL_RAD, lambda m: RotatingDF(m.df, 1.0, L0=0.5)))
    specs.append(("CL tangential + tanh", "L0=0.5", CL_TAN, lambda m: RotatingDF(m.df, 1.0, L0=0.5)))
    for om in [0.03, 0.06, 0.1]:
        specs.append(
            ("rigid rotator", f"omega={om}", h_rigid_rotator_king(om), lambda m, om=om: rigid(m, om))
        )
    for umax in [0.5, 1.0, 1.5, 2.5]:
        for lam in [0.5, 1.0, 2.0]:
            L1 = lam * rhK
            u = u_differential(2 * umax / L1, L1)
            specs.append(
                (
                    "differential rotator",
                    f"u={umax},L1={lam}rh",
                    h_orientation_average(u, W0),
                    lambda m, u=u: differential_rotator_king(m, u),
                )
            )
    for umax in [1.0, 2.0]:
        for lam in [0.5, 1.0]:
            L1 = lam * rhK
            u = u_differential(2 * umax / L1, L1)
            specs.append(
                (
                    "differential + CL radial",
                    f"u={umax},L1={lam}rh",
                    h_mult(h_orientation_average(u, W0), CL_RAD),
                    lambda m, u=u: differential_rotator_king(m, u, CL_RAD),
                )
            )
    return specs


rows, keep = [], {}
for W0 in W0s:
    rhK = solve_mode2(f1K, h_isotropic(), W0).r_half
    for fam, lab, h, rotb in make_specs(W0, rhK):
        t = time.time()
        try:
            m = solve_mode2(f1K, h, W0)
            rot = rotb(m)
            tab = AxisymTable(m, rot) if hasattr(rot, "H") else make_table(m, rot)
        except Exception as e:  # noqa: BLE001 -- report and continue the scan
            print(f"  {fam} {lab} W0={W0}: FAILED {e}", flush=True)
            continue
        for inc in INCLS:
            cur = ShapeCurves(m, rot, inc, R=np.geomspace(m.r[1] * 10, m.r_t * 0.95, 40), table=tab)
            sc, c2, parts, n = fit_scales(cur, data)
            eps_rh = float(np.interp(np.log(m.r_half), np.log(cur.R), cur.eps))
            rows.append(
                dict(
                    family=fam,
                    label=lab,
                    W0=W0,
                    incl=inc,
                    chi2=c2,
                    n=n,
                    r0=sc.r0,
                    v0=sc.v0,
                    d=sc.d,
                    eps_rh=eps_rh,
                    **{f"chi2[{k}]": v[0] for k, v in parts.items()},
                )
            )
            key = (fam, lab, W0, inc)
            keep[key] = (cur, sc)
        best = min(
            (r for r in rows if r["family"] == fam and r["label"] == lab and r["W0"] == W0),
            key=lambda r: r["chi2"],
        )
        print(
            f"  {fam:28s} {lab:12s} W0={W0:4.1f}: best chi2={best['chi2']:8.1f}/{best['n']} at i={best['incl']:.0f}  ({time.time() - t:.0f}s)",
            flush=True,
        )

df = pd.DataFrame(rows).sort_values("chi2")
out_csv = os.path.join(ROOT, "data", "interim", f"{par['gaia_name']}_rotation_families.csv")
df.to_csv(out_csv, index=False)
best_per_family = df.groupby("family").head(1)
print("\nBest per family:")
print(
    best_per_family[["family", "label", "W0", "incl", "chi2", "n", "r0", "v0", "d", "eps_rh"]].to_string(
        index=False
    )
)
print("\nchi2 by dataset (best per family):")
print(best_per_family[[c for c in df.columns if c.startswith("chi2[")] + ["family"]].to_string(index=False))

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(2, 3, figsize=(15, 8.5))
panels = [
    ("sig_R", "masyr", r"$\sigma_R$ [mas/yr]"),
    ("sig_T", "masyr", r"$\sigma_T$ (about mean) [mas/yr]"),
    ("vT", "masyr", r"$|\langle v_T\rangle|$ [mas/yr]"),
    ("sig_los", "kms", r"$\sigma_{\rm los}$ [km/s]"),
    ("A_los", "kms", r"LOS rotation amplitude $A$ [km/s]"),
]
by = {s["label"]: s for s in data["sets"]}
for (key, unit, ylab), a in zip(panels, ax.ravel()):
    for s in data["sets"]:
        if s["key"] == key:
            mk = "o" if s["label"].startswith("Gaia") else ("s" if s["label"].startswith("HST") else "D")
            a.errorbar(
                s["R"],
                np.abs(s["value"]) if key == "vT" else s["value"],
                s["err"],
                fmt=mk,
                ms=3,
                color="k",
                alpha=0.6,
                label=s["label"],
            )
    a.set_xscale("log")
    a.set_ylabel(ylab)
    a.set_xlabel("projected radius R [arcmin]")
Rp = np.geomspace(0.1, 0.5 * par["rt_arcmin"], 200)
for _, r in best_per_family.iterrows():
    cur, sc = keep[(r["family"], r["label"], r["W0"], r["incl"])]
    lab = f"{r['family']} ({r['label']}, W0={r['W0']:g}, i={r['incl']:.0f}): chi2={r['chi2']:.0f}/{r['n']}"
    for (key, unit, _), a in zip(panels, ax.ravel()):
        a.plot(Rp, predict(cur, sc, Rp, key, unit), lw=1.2, label=lab if key == "sig_R" else None)
    # ratios panel
    sT = predict(cur, sc, Rp, "sig_T", "masyr")
    sR = predict(cur, sc, Rp, "sig_R", "masyr")
    vT = predict(cur, sc, Rp, "vT", "masyr")
    (l,) = ax[1, 2].plot(Rp, sT / sR, lw=1.2)
    ax[1, 2].plot(Rp, np.sqrt(sT**2 + vT**2) / sR, lw=1.2, ls="--", color=l.get_color())
g = by.get("Gaia sigma_R")
gT = by.get("Gaia sigma_T")
gv = by.get("Gaia <v_T>")
if g is not None and gT is not None and gv is not None:
    rat = gT["value"] / g["value"]
    e = rat * np.hypot(gT["err"] / gT["value"], g["err"] / g["value"])
    tot = np.sqrt(gT["value"] ** 2 + gv["value"] ** 2) / g["value"]
    ax[1, 2].errorbar(
        g["R"], rat, e, fmt="o", ms=3, color="k", label=r"Gaia $\sigma_T/\sigma_R$ (about mean)"
    )
    ax[1, 2].errorbar(
        g["R"], tot, e, fmt="o", ms=3, mfc="none", color="k", label=r"Gaia $\sqrt{\sigma_T^2+v_T^2}/\sigma_R$"
    )
for lbl in ("HST sigma_R",):
    h_, hT = by.get("HST sigma_R"), by.get("HST sigma_T")
    if h_ is not None and hT is not None:
        ax[1, 2].errorbar(
            h_["R"],
            hT["value"] / h_["value"],
            0.03,
            fmt="s",
            ms=3,
            color="grey",
            label=r"HST $\sigma_T/\sigma_R$",
        )
ax[1, 2].axhline(1, color="k", lw=0.5)
ax[1, 2].set_xscale("log")
ax[1, 2].set_ylim(0.6, 1.5)
ax[1, 2].set_ylabel(r"$\sigma_T/\sigma_R$ (solid: rotation removed; dashed: included)")
ax[1, 2].set_xlabel("projected radius R [arcmin]")
ax[1, 2].legend(fontsize=7)
ax[0, 0].legend(fontsize=6, loc="lower left")
fig.suptitle(f"{par['display']}: rotating model families against the measured profiles, best fit of each family")
fig.tight_layout()
fig.savefig(os.path.join(FIG, f"{par['gaia_name']}_rotation_families.png"), dpi=120)
print("saved", out_csv)
