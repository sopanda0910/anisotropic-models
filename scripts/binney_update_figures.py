"""The four M4 figures of r_updates/UPDATE.md that are made only for that document.

  m4_density.png       star counts against the old and new density models
  m4_anisotropy.png    which anisotropies fit at fixed density, and sigma_T/sigma_R on the sky
  m4_blurred_gaia.png  in which cells of radius, speed and direction each model fails
  m4_black_hole.png    ln L against black-hole mass for M4, and the limits found for fake clusters

The other figures in r_updates/figures are copies from figures/ (see Appendix D of UPDATE.md).
Needs the results of fixed_rho.py, fixed_rho_scan.py, fixed_rho_mocks.py, fixed_rho_errors.py and fixed_rho_joint.py.
Usage: PYTHONIOENCODING=utf8 PYTHONPATH=.:scripts .venv/Scripts/python scripts/binney_update_figures.py
"""

import json
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

import coarse_compare as CC  # noqa: E402
import fixed_rho as X  # noqa: E402
import fixed_rho_mocks as M  # noqa: E402

OUT = os.path.join(X.ROOT, "r_updates/figures")
INTERIM = os.path.join(X.ROOT, "data/interim/NGC6121_")
BLUE, ORANGE, GREEN, VIOLET, RED, GREY = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#ec4647", "#666666"
INK = "#191919"
N_SIM = 6  # simulations added up for the blurred comparison (each holds CC.COPIES copies of every star)

# the three models compared on the sky: name -> (ra [r_h], alpha)
MODELS = {"isotropic": (np.inf, 0.0), "tangential, best of grid": (3.0, -2.0), "radial": (1.0, 0.5)}

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#e6e6e6",
        "axes.axisbelow": True,
        "axes.titlesize": 10.5,
        "axes.titlelocation": "left",
        "legend.frameon": False,
        "legend.fontsize": 8.5,
        "lines.linewidth": 2,
    }
)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=150)
    plt.close(fig)
    print("wrote", name, flush=True)


def model_label(name):
    """legend text of a model, with its parameters"""
    ra, al = MODELS[name]
    return name + (f" ($r_a$ = {ra:.0f} $r_h$, α = {al:g})" if al else "")


def mark_rh(ax, y):
    """dotted line at the projected half-light radius, labelled at height y (fraction of the axis)"""
    ax.axvline(M.RH, color="#999999", ls=":", lw=1)
    ax.text(M.RH * 1.05, y, "$r_h$", color=GREY, transform=ax.get_xaxis_transform())


def fig_density(S):
    """Left: projected density of the old and new models. Right: counted / predicted stars in rings."""
    old = np.array(json.load(open(X.OUT))["old"])
    C = M.counts(S, S.data, S.Rh)
    R_hst = 0.5 * (X.HE[1:] + X.HE[:-1])  # ring centres [arcmin]
    x = np.geomspace(0.03, 60, 300)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4), constrained_layout=True)
    cases = (
        (old, ORANGE, "old model (Gaia counts only, R > 2′)", "s"),
        (S.q, BLUE, "new model (HST and Gaia counts)", "o"),
    )
    for q, c, lab, mk in cases:
        g, n, m = C.rings(q)  # Gaia (R, observed, expected); HST observed; HST expected
        shape = C.shape(q)
        N = C.lnl(q, True)[2]
        ax[0].loglog(x, N * shape(x), color=c, label=lab)
        short = lab.split(" (")[0]
        ax[1].errorbar(R_hst, n / m, np.sqrt(n) / m, fmt=mk, color=c, ms=6, label=f"HST counts / {short}")
        ax[1].errorbar(
            g[:, 0],
            g[:, 1] / g[:, 2],
            np.sqrt(g[:, 1]) / g[:, 2],
            fmt=mk,
            color=c,
            mfc="white",
            ms=6,
            label=f"Gaia counts (with field) / {short}",
        )
        print(lab, "HST", np.round(n / m, 2), "Gaia", np.round(g[:, 1] / g[:, 2], 3))
    for a, y in zip(ax, (0.95, 0.03)):
        a.set_xlabel("projected radius R [arcmin]")
        mark_rh(a, y)
    ax[0].set(
        ylabel="cluster stars per arcmin² (Gaia sample, G < 19)",
        title="Projected density of the models",
        ylim=(1e-3, None),
    )
    ax[0].legend(loc="lower left")
    ax[1].axhline(1, color=INK, lw=1)
    ax[1].set(
        xscale="log",
        ylabel="stars counted / stars predicted",
        title="Star counts against each model (1 = agreement)",
    )
    ax[1].legend(loc="upper right")
    save(fig, "m4_density.png")


def read_scan():
    """{ra: [(alpha, ln L above isotropic)]} from the log of fixed_rho_scan.py"""
    scan = {}
    for line in open(os.path.join(X.ROOT, "logs/M4_fixed_rho_ext.log")):
        r = re.match(r"ra ([\d.]+) al ([-\d.]+): gain over isotropic ([-\d.]+)", line)
        if r:
            scan.setdefault(float(r[1]), []).append((float(r[2]), float(r[3])))
    return scan


def fig_anisotropy(S):
    """Left: ln L of each anisotropy at fixed density. Right: sigma_T/sigma_R against the binned data.
    Returns {model name: result of fixed_rho.profile} for the next figure."""
    scan = read_scan()
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.5), constrained_layout=True)
    for ra, c, mk in zip((1.0, 2.0, 3.0, 5.0), (RED, ORANGE, BLUE, VIOLET), "svoD"):
        v = np.array(sorted(scan[ra] + [(0.0, 0.0)]))  # alpha = 0 is the isotropic model
        ax[0].plot(v[:, 0], v[:, 1], mk + "-", color=c, ms=6, label=f"$r_a$ = {ra:.0f} $r_h$")
    ax[0].axhline(0, color=INK, lw=1)
    ax[0].axvline(0, color=INK, lw=1)
    ax[0].set(
        xlabel="Cuddeford–Louis α   (← tangential | radial →)",
        ylabel="ln L − ln L(isotropic)   (higher = better fit)",
        title="Fit to the M4 stars, density held fixed",
    )
    ax[0].legend(loc="lower left", title="anisotropy radius")
    fits = {}
    for (name, (ra, al)), c, ls in zip(MODELS.items(), (GREY, BLUE, RED), ("--", "-", "-")):
        ff = S.ref if name.startswith("tang") else M.form(S.base, S.r0, ra, al) if al else M.CLForm(S.base)
        fits[name] = X.profile(ff, S.data, S.best, S.P)
        T = ff.table(np.ones(1))
        R = T.R * S.r0
        k = (R > 0.1) & (R < 22)
        ax[1].plot(
            R[k], np.sqrt(T.mom["sT2"] / T.mom["sR2"])[k], color=c, ls=ls, label="model: " + model_label(name)
        )
    for survey, c, mk, lab in (("hst", ORANGE, "D", "data: HST"), ("gaia", GREEN, "o", "data: Gaia DR4")):
        P = pd.read_csv(INTERIM + f"prof_{survey}.csv")
        P = P[(P.n_mem >= 150) & (P.R < 25)]
        ax[1].errorbar(P.R, P.ratio, P.e_ratio, fmt=mk, color=c, ms=5, lw=1, label=lab)
    mark_rh(ax[1], 0.03)
    ax[1].set(
        xscale="log",
        ylim=(0.78, 1.36),
        xlabel="projected radius R [arcmin]",
        ylabel="$σ_T/σ_R$ of proper motions   (> 1 tangential)",
        title="Anisotropy on the sky",
    )
    ax[1].legend(loc="upper left", fontsize=8)
    save(fig, "m4_anisotropy.png")
    return fits


def fig_blurred(S, fits):
    """Pulls (observed - predicted) / noise of Gaia star counts in cells of radius x speed x direction."""
    rng = np.random.default_rng(3)
    cmap = LinearSegmentedColormap.from_list("d", ["#1c5cab", "#86b6ef", "#f0efec", "#f0a08f", "#b3261e"])
    data = S.data
    observed = {
        k: s["u"].reshape(len(s["R"]), -1) - (S.best["dv_los"] if k == "los" else 0)
        for k, s in data.sets.items()
    }
    layout = None
    fig, ax = plt.subplots(2, 3, figsize=(12.5, 8), constrained_layout=True)
    for j, name in enumerate(MODELS):
        _, F, f, _, _ = fits[name]
        tot = None
        for _ in range(N_SIM):
            v, _ = CC.simulate(F, f, rng)
            layout = layout or CC.layout(v, data, 6)  # cells defined once, by the isotropic model
            c = CC.counts(v, data, layout, 3)
            tot = c if tot is None else {k: tot[k] + c[k] for k in c}
        n = CC.counts(observed, data, layout, 3)
        chi2, dof, pull, _ = CC.compare(n["gaia"], tot["gaia"], N_SIM * CC.COPIES["gaia"])
        print(f"{name}: Gaia chi2 {chi2:.0f} / {dof}", flush=True)
        edges = layout["gaia"][0]
        for i, (k, lab) in enumerate(
            ((0, "stars moving radially (within 30°)"), (2, "stars moving tangentially (within 30°)"))
        ):
            a = ax[i, j]
            im = a.imshow(pull[:, :, k], cmap=cmap, vmin=-4, vmax=4, aspect="auto")
            a.grid(False)
            a.tick_params(length=0)
            a.set_xticks(range(6), ["1\nslowest", "2", "3", "4", "5", "6\nfastest"])
            a.set_yticks(
                range(len(pull)),
                [f"{p:.1f}–{w:.1f}" for p, w in zip(edges[:-1], edges[1:])] if j == 0 else [""] * len(pull),
            )
            a.set_title((f"{model_label(name)}\nχ² = {chi2:.0f}, {dof} degrees of freedom\n" if i == 0 else "") + lab)
            for y, x in np.ndindex(pull.shape[:2]):
                z = pull[y, x, k]
                a.text(
                    x,
                    y,
                    f"{z:+.1f}",
                    ha="center",
                    va="center",
                    fontsize=7.5,
                    color="white" if abs(z) > 3 else INK,
                )
            for sp in a.spines.values():
                sp.set_visible(False)
        ax[1, j].set_xlabel("class of proper-motion speed")
    for a in ax[:, 0]:
        a.set_ylabel("projected radius R [arcmin]")
    fig.colorbar(im, ax=ax, shrink=0.7, extend="both", label="(stars observed − predicted) / expected noise")
    save(fig, "m4_blurred_gaia.png")
    kms = M.X.LK.K_PM * S.best["d"]  # mas/yr -> km/s
    print("speed-class limits [km/s] in each ring:")
    for lo, hi, q in zip(edges[:-1], edges[1:], layout["gaia"][1]):
        print(f"  {lo:.1f}-{hi:.1f}': {np.round(q * kms, 1)}")


def fig_black_hole():
    """Left: ln L against black-hole mass for M4. Right: 95% limits found for fake clusters of known mass."""
    joint = json.load(open(INTERIM + "fixed_rho_joint.json"))
    errors = json.load(open(INTERIM + "fixed_rho_errors.json"))
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.5), constrained_layout=True)
    mass = 100 * np.array([0, 0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015])  # % of the stellar mass
    # the two isotropic profiles are the values printed in logs/M4_fixed_rho_ext.log
    coarse = [0, 0.25, 0.5, 0.75, 1, 1.5]
    ax[0].plot(
        coarse,
        [0, 9.9, 17.4, 23.5, 27.7, 28.4],
        "s-",
        color=ORANGE,
        label="old density, isotropic (wrong core)",
    )
    ax[0].plot(coarse, [0, 2.5, 3.3, 1.5, -4.4, -34.0], "v--", color=GREY, label="new density, isotropic")
    ax[0].plot(mass, joint["0"]["fixed"]["prof"], "o-", color=BLUE, label="new density, best anisotropy")
    ax[0].plot(
        mass, joint["0"]["joint"]["prof"], "D:", color=VIOLET, label="same, density free within the counts"
    )
    ax[0].axhline(0, color=INK, lw=1)
    ax[0].set(
        xlabel="black-hole mass [% of the stellar mass]",
        ylabel="ln L − ln L(no black hole)   (higher = better fit)",
        title="M4",
        ylim=(-36, 32),
    )
    ax[0].legend(fontsize=8, loc="lower left")
    truth, seeds = [0, 0.5, 1], ("20001", "20002", "20003")
    cases = (
        ("density fixed at the fit to the counts", BLUE, "o", [errors[i]["B"]["limit"] for i in seeds]),
        (
            "density free within the counts (one step)",
            VIOLET,
            "D",
            [joint[i]["joint"]["limit"] for i in seeds],
        ),
        ("true density used", GREEN, "^", [errors[i]["C"]["limit"] for i in seeds]),
    )
    for k, (lab, c, mk, lim) in enumerate(cases):
        ax[1].plot(np.array(truth) + 0.025 * (k - 1), 100 * np.array(lim), mk, color=c, ms=9, label=lab)
        print(lab, np.round(100 * np.array(lim), 2))
    d = [-0.1, 1.2]
    ax[1].plot(d, d, color=INK, lw=1)
    ax[1].fill_between(d, d, -0.1, color="#f3d9d7", alpha=0.6, lw=0)
    ax[1].text(
        0.48,
        0.12,
        "limit below the true mass:\nshould happen in only 5% of cases",
        fontsize=9,
        color="#8a2b20",
    )
    ax[1].set(
        xlim=(-0.1, 1.15),
        ylim=(0, 1.25),
        xlabel="true black-hole mass of the fake cluster [% of the stellar mass]",
        ylabel="95% upper limit found [% of the stellar mass]",
        title="Test on three fake clusters",
    )
    ax[1].legend(fontsize=8, loc="upper left")
    save(fig, "m4_black_hole.png")


if __name__ == "__main__":
    setup = M.Setup()
    fig_density(setup)
    results = fig_anisotropy(setup)
    fig_blurred(setup, results)
    fig_black_hole()
