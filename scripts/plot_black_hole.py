"""Figure: how far out does a central black hole change a King model (W0 = 7)? (THEORY §11.3)

Density and radial dispersion in space (top), and the observable line-of-sight dispersion with its ratio
to the model without a black hole (bottom), for black holes of 0.1, 0.3 and 1% of the stellar mass.
Writes figures/families/black_hole_observable.png; the test suite (tests/validate_families.py) draws the
related figure black_hole.png.

Usage: PYTHONPATH=. .venv/Scripts/python scripts/plot_black_hole.py
"""

import os, warnings
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gcdf.df import f1_lowered_isothermal, h_isotropic
from gcdf.selfconsistent import solve_mode2, solve_mode2_bh

warnings.filterwarnings("ignore")
f1K = f1_lowered_isothermal(1)
W0 = 7
mus = [0.0, 0.001, 0.003, 0.01]
models = {
    mu: (solve_mode2(f1K, h_isotropic(), W0) if mu == 0 else solve_mode2_bh(f1K, h_isotropic(), W0, mu))
    for mu in mus
}
m0 = models[0.0]
rr = np.geomspace(1e-4, 30, 200)
RR = np.geomspace(1e-4, 30, 70)
p0 = m0.project(RR)
fig, ax = plt.subplots(2, 2, figsize=(11, 8))
for mu, m in models.items():
    mo = m.moments(rr[rr < m.r_t * 0.9])
    r = mo["r"]
    pr = m.project(RR)
    lab = "no black hole" if mu == 0 else rf"$M_\bullet/M_*$ = {mu:g}  ($r_{{\rm infl}}$={m.r_infl:.2f} $r_0$)"
    (l,) = ax[0, 0].loglog(r, mo["rho"] / m0.rho0, label=lab)
    c = l.get_color()
    ax[0, 1].semilogx(r, np.sqrt(mo["sigma_r2"]), color=c)
    ax[1, 0].semilogx(RR, pr["sig_los"], color=c)
    ax[1, 1].semilogx(RR, pr["sig_los"] / p0["sig_los"], color=c)
    if mu > 0:
        for a in ax.ravel():
            a.axvline(m.r_infl, color=c, ls=":", lw=0.9)
        # Kepler expectation for the intrinsic dispersion deep inside r_infl
        rk = r[r < 0.05 * m.r_infl]
        ax[0, 1].semilogx(rk, np.sqrt(4 / 11 * m.M_bh / rk), color=c, ls="--", lw=0.8)
ax[0, 0].set_ylabel(r"density $\rho/\rho_0$ ($\rho_0$: centre without black hole)")
ax[0, 0].set_ylim(1e-5, 1e6)
ax[0, 0].legend(fontsize=8)
ax[0, 0].set_title(r"in space: Bahcall-Wolf cusp $\rho\propto r^{-7/4}$ inside $r_{\rm infl}$", fontsize=10)
ax[0, 1].set_ylabel(r"radial dispersion $\sigma_r/\sigma$")
ax[0, 1].set_ylim(0, 4)
ax[0, 1].set_title(r"in space: Kepler $\sigma_r^2 = \frac{4}{11}GM_\bullet/r$ (dashed)", fontsize=10)
ax[1, 0].set_ylabel(r"line-of-sight dispersion $\sigma_{\rm los}/\sigma$")
ax[1, 0].set_ylim(0, 4)
ax[1, 0].set_title("on the sky: what is observed", fontsize=10)
ax[1, 1].set_ylabel(r"$\sigma_{\rm los}$ / $\sigma_{\rm los}$ without black hole")
ax[1, 1].axhline(1, color="k", lw=0.5)
ax[1, 1].set_title("on the sky: increase, diluted by core stars along the line of sight", fontsize=10)
for a in ax[0]:
    a.set_xlabel(r"radius in space $r/r_0$")
for a in ax[1]:
    a.set_xlabel(r"projected radius $R/r_0$")
for a in ax.ravel():
    a.set_xlim(1e-4, 30)
fig.suptitle(
    r"King $W_0=7$ + central black hole; dotted lines: $r_{\rm infl}$ ($M_*(<r)=2M_\bullet$).  "
    r"For 47 Tuc $r_0\approx 20''$, innermost HST bin $\approx 0.4\,r_0$",
    fontsize=10,
)
fig.tight_layout()
os.makedirs("figures/families", exist_ok=True)
fig.savefig("figures/families/black_hole_observable.png", dpi=130)
for mu, m in models.items():
    if mu > 0:
        pr = m.project(np.array([0.1, 0.4, 1.0]))
        print(
            f"mu={mu}: r_infl={m.r_infl:.3f} r0; sigma_los boost at R=0.1,0.4,1 r0:",
            np.round(pr["sig_los"] / m0.project(np.array([0.1, 0.4, 1.0]))["sig_los"], 3),
        )
