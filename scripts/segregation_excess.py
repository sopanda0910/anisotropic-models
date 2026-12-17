"""Can mass segregation fake a central black hole in the mass-follows-light Jeans fit? (THEORY §24.3)

The Jeans model of M4 (scripts/jeans_fit.py) takes the mass density to follow the tracer stars (Gaia/HST stars of
0.5-0.85 Msun, near the turn-off). In a mass-segregated cluster the total mass is distributed differently: heavy
remnants (white dwarfs above the tracer mass, neutron stars, retained stellar black holes) sink inward, low-mass
stars move out. Whatever mass the real cluster holds near the centre beyond the mass-follows-light prediction is
what a point mass mu in the fit can absorb. This script measures that excess in multimass King models
(gcdf.multimass.solve_multimass, LIMEPY conventions of Gieles & Zocchi 2015, validated against LIMEPY in
tests/validate_families; delta = 1/2, mass function of gcdf.massfunction with remnants):

    excess(r) = [M_tot(<r) - M_tot N_tr(<r) / N_tr] / M_tot,

with N_tr(<r) the number of tracer stars inside r (the fit's luminous profile) and M_tot the total mass. Positive
values mean more mass at the centre than mass-follows-light (what a black hole would mimic), negative ones less.
Rows: central concentration W0 in 5-8 (M4's King W0 ~ 6-7) and the fraction of stellar-mass black holes retained.

Usage: PYTHONPATH=. .venv/Scripts/python scripts/segregation_excess.py [f_BH list] [W0 list] | plot
       e.g. ... segregation_excess.py 0.1,0.2 6,7   (new rows are merged into the existing JSON; figure redrawn)
Writes data/interim/segregation_excess.json and r_updates/figures/segregation_excess.png.
"""

import json
import warnings

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gcdf.massfunction import present_day_mf
from gcdf.multimass import solve_multimass

warnings.filterwarnings("ignore")
W0S = (5.0, 6.0, 7.0, 8.0)
F_BH = (0.0, 0.005, 0.01)          # fraction of the stellar-mass black holes (initial mass > 20 Msun) retained
R_REPORT = (0.05, 0.1, 0.2, 0.5)   # radii [units of the 3D half-mass radius r_h,m]
TRACER = (0.5, 0.9)                # tracer star masses [Msun]: main-sequence stars near the turn-off


def excess(W0, f_bh):
    """Excess central mass profile of one multimass model; None if the multimass iteration does not converge."""
    mj, Mj, kind = present_day_mf(f_NS=0.05, f_BH=f_bh)
    m = solve_multimass(mj, Mj, W0, x_max=14.0)
    r = np.asarray(m.r)
    if not np.all(np.isfinite(m.mass_j[:, -1])) or m.iterations[-1] > 1e-6:
        return None
    tr = np.array([(k == "MS") and TRACER[0] <= x <= TRACER[1] for k, x in zip(kind, mj)])
    rho = m.rho_j.sum(0)                                          # total mass density
    nu = (m.rho_j[tr] / mj[tr, None]).sum(0)                       # tracer number density
    shell = 4 * np.pi * r * r
    cum = lambda y: np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(r))])
    Ntr, Mtot = cum(shell * nu), cum(shell * rho)
    ex = (Mtot - Mtot[-1] * Ntr / Ntr[-1]) / Mtot[-1]
    rh = np.interp(0.5, Mtot / Mtot[-1], r)                         # 3D half-mass radius
    bh_frac = float(Mj[[k == "BH" for k in kind]].sum() / Mj.sum())
    return dict(r=(r / rh).tolist(), excess=ex.tolist(), bh_mass_fraction=bh_frac,
                at={f"{x:g}": float(np.interp(x, r / rh, ex)) for x in R_REPORT},
                tracer_mean_mass=float((mj[tr] * Mj[tr]).sum() / Mj[tr].sum()))


def main():
    import os
    import sys
    if sys.argv[1:] == ["plot"]:   # redraw the figure from the saved JSON
        plot(json.load(open("data/interim/segregation_excess.json")))
        return
    f_bh = [float(v) for v in sys.argv[1].split(",")] if len(sys.argv) > 1 else F_BH
    w0s = [float(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 else W0S
    path = "data/interim/segregation_excess.json"
    res = json.load(open(path)) if os.path.exists(path) and len(sys.argv) > 1 else {}
    for fb in f_bh:
        for W0 in w0s:
            try:
                e = excess(W0, fb)
            except Exception as err:  # the iteration can fail for strongly segregated, BH-rich models
                e = None
                print(f"W0 {W0} f_BH {fb}: failed ({err})")
            key = f"W0={W0:g},f_BH={fb:g}"
            res[key] = e
            if e:
                print(f"{key}: BH mass {e['bh_mass_fraction']:.2%} of total; excess at r/r_h "
                      + "  ".join(f"{k}: {v:+.2%}" for k, v in e["at"].items()), flush=True)
    json.dump(res, open(path, "w"), indent=1)

    plot(res)


RH_ARCMIN = 7.34   # M4's 3D half-mass radius (3.95 pc, Baumgardt) at 1.85 kpc [arcmin]


def plot(res):
    """Excess central mass against r/r_h,m for the M4-like models (W0 = 6, 7): colour = black holes retained (as a
    fraction of the cluster mass), line style = W0. Grey band: M4's central mass from the Jeans fit; dotted line: the
    scale of M4's best extended dark mass (0.24')."""
    fig, ax = plt.subplots(figsize=(8.0, 6.2))
    groups = {}  # BH mass fraction -> colour
    palette = ["#3a6ea5", "#2e8b57", "#e69f00", "#c0504d", "#7b5ea7"]
    for key, e in sorted(res.items(), key=lambda kv: (kv[1] or {}).get("bh_mass_fraction", 0)):
        if not e:
            continue
        W0, fb = (float(v.split("=")[1]) for v in key.split(","))
        if W0 not in (6.0, 7.0) or fb == 0.005:   # 0.5% retention (0.05% of mass) looks like 1%: left out for clarity
            continue
        frac = round(e["bh_mass_fraction"], 4)
        col = groups.setdefault(frac, palette[len(groups) % len(palette)])
        ax.plot(e["r"], 100 * np.array(e["excess"]), color=col, ls="-" if W0 == 6 else "--", lw=1.8,
                label=f"W0 = {W0:g}, stellar BHs {frac:.1%} of the mass")
    ax.axhline(0, color="0.5", lw=0.8)
    ax.axhspan(1.25 - 0.3, 1.63, color="0.85", zorder=0,
               label="M4 Jeans fit: central point mass 1.25% (95% limit 1.63%)")
    ax.axvline(0.24 / RH_ARCMIN, color="k", ls=":", lw=1,
               label="scale of M4's best extended dark mass (0.24', 0.03 r_h)")
    ax.set_xscale("log")
    ax.set_xlim(0.01, 3)
    ax.set_ylim(-8, 2.5)
    ax.set_xlabel("radius r / r_h,m (3D half-mass radius; M4: r_h,m = 3.95 pc = 7.3')")
    ax.set_ylabel("mass inside r beyond\nmass-follows-light [% of total]")
    ax.set_title("Can mass segregation mimic M4's central mass?\n(multimass King models; tracer stars 0.5-0.9 Msun)")
    ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig("r_updates/figures/segregation_excess.png", dpi=130)
    print("figure r_updates/figures/segregation_excess.png")


if __name__ == "__main__":
    main()
