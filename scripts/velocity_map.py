"""Rescaled velocity maps: every star's (v_R, v_T) in units of the model's escape speed v_esc(R).

Dividing by v_esc(R) = sqrt(2 [E_max - Phi(R)]), the largest speed a bound star seen at projected radius R
can have, lines up the truncation at all radii. Bound stars measured without error lie inside the unit circle.
The data are compared with mock catalogues drawn from the fitted model AT THE SAME STARS: same radii, errors,
mass groups and field stars (Gaia: field mixture of the membership fit, with the fitted cluster
fraction at each radius; HST: cluster fraction fitted per cell, field stars left out by a cut |v| < 1.5 v_esc).
So selection, errors and contamination affect data and mocks alike; nothing is deconvolved.
Parameters come from the fit_star CSV; nothing is refitted.

Usage: PYTHONPATH=. .venv/Scripts/python scripts/velocity_map.py NGC6121 --tag v3 --model '["King","king",{"W0":5,"g":2}]'
Output: figures/fitstar/<cluster>_velocity_map_<tag>_<label>.png, data/interim/<same>.csv
"""

import os
import sys
import json
import argparse
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from gcdf import likelihood as LK
from fit_star import build, tables_for
from fit_star_residuals import star_terms, draw_velocities

PANELS = [
    ("hst", 0.0, 3.0, "HST, R < 2.5'"),
    ("gaia", 2.0, 6.0, "Gaia, 2-6'"),
    ("gaia", 6.0, 12.0, "Gaia, 6-12'"),
    ("gaia", 12.0, 20.0, "Gaia, 12-20'"),
]
CUT = 1.5


def draw_field(s, sc, fl, rng):
    """Gaia field stars at the positions of s: mixture component, its Gaussian, plus the star's errors."""
    f, N = s["field"], len(s["R"])
    k = (
        (rng.random(N)[:, None] > np.cumsum(f["W"] / f["W"].sum(1, keepdims=True), 1))
        .sum(1)
        .clip(0, len(f["m"]) - 1)
    )
    a = s["Cxy"][:, 0] * sc**2 + fl**2 + f["T"][k, 0, 0]
    b = s["Cxy"][:, 1] * sc**2 + f["T"][k, 0, 1]
    c = s["Cxy"][:, 2] * sc**2 + fl**2 + f["T"][k, 1, 1]
    z = rng.normal(size=(N, 2))
    x = f["m"][k, 0] + np.sqrt(a) * z[:, 0]
    y = f["m"][k, 1] + b / np.sqrt(a) * z[:, 0] + np.sqrt(c - b * b / a) * z[:, 1]
    co, sn = np.cos(s["theta"]), np.sin(s["theta"])
    return np.stack([co * x + sn * y, -sn * x + co * y], 1)


def stats(w):
    """Shape numbers of one panel. w: (N, 2) velocities in units of v_esc(R), |w| < CUT."""
    sd = np.sqrt(np.mean(w**2, 0))
    k = np.mean(w**4, 0) / sd**4 - 3
    sp = np.hypot(*w.T)
    return dict(
        sd_R=sd[0],
        sd_T=sd[1],
        T_over_R=sd[1] / sd[0],
        kurt_R=k[0],
        kurt_T=k[1],
        n_fast=np.sum(sp > 0.8),
        n_out=np.sum(sp > 1.0),
    )


def main():
    """Read the stored fit, check that its ln L is reproduced, and draw the figure."""
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--tag", default="v3")
    ap.add_argument("--model", required=True)
    ap.add_argument("--rfrac", type=float, default=1.0)
    ap.add_argument("--nmock", type=int, default=200)
    a = ap.parse_args()
    label, fam, par = json.loads(a.model)
    data = LK.load_stars(a.name, positions=True, R_max_frac_rt=a.rfrac)
    cl, display = data.params["gaia_name"], data.params["display"]
    fit = pd.read_csv(os.path.join(ROOT, "data", "interim", f"{cl}_fitstar_{fam}_{a.tag}.csv"))
    for k, v in par.items():
        fit = fit[np.isclose(fit[k], v)]
    assert len(fit) == 1, f"{len(fit)} stored fits match {par}"
    fit = fit.iloc[0]
    best = {k: float(fit[k]) for k in ("r0", "v0", "d") + LK.ERR_KEYS if k in fit and np.isfinite(fit[k])}
    err = {k: v for k, v in best.items() if k in LK.ERR_KEYS}
    T, data, _, _ = tables_for(fam, build(fam, par), data, a.name, True)
    tot, _, qs = LK.loglike(T, data, best["r0"], best["v0"], best["d"], err, return_q=True)
    tot += LK.log_prior(best, json.loads(fit["opts"])["priors"])
    print(f"lnL {tot:.3f}, stored {fit['lnL']:.3f}")
    assert abs(tot - fit["lnL"]) < 0.05, "stored fit not reproduced"
    e = dict(LK.DEFAULT_ERR, **err)
    rng = np.random.default_rng(1)
    keys = [k for k, s in data.sets.items() if s["kind"] == "pm"]
    parent = {k: data.sets[k].get("parent", k) for k in keys}
    vesc, frac = {}, {}
    for k in keys:
        s, t = data.sets[k], LK._table(T, k)
        # bound speed at R in mas/yr; NaN outside the model
        vesc[k] = (
            np.interp(np.log(s["R"] / best["r0"]), np.log(t.R), t.V, right=np.nan)
            * best["v0"]
            / (LK.K_PM * best["d"])
        )
        if parent[k] == "gaia":
            N, nf = qs[k + "_counts"]
            cs = N * LK.sigma_shape(t, s["R"], best["r0"])
            frac[k] = cs / (cs + nf)
    R = {p: np.concatenate([data.sets[k]["R"] for k in keys if parent[k] == p]) for p in ("hst", "gaia")}

    def scaled(sets):
        """Velocities in units of the local escape speed, joined by survey."""
        return {
            p: np.concatenate([sets[k] / vesc[k][:, None] for k in keys if parent[k] == p])
            for p in ("hst", "gaia")
        }

    obs = scaled({k: data.sets[k]["u"] for k in keys})
    real = {k: s["u"] for k, s in data.sets.items()}
    bins = np.linspace(-CUT, CUT, 49)
    b1 = np.linspace(-CUT, CUT, 31)
    H, M1, S = [0] * len(PANELS), [[] for _ in PANELS], [[] for _ in PANELS]
    pick = lambda w, p, lo, hi: w[p][
        (R[p] >= lo) & (R[p] < hi) & (np.hypot(*np.nan_to_num(w[p], nan=9e9).T) < CUT)
    ]
    for _ in range(a.nmock):
        mock = draw_velocities(T, data, best, rng)
        u = {}
        for k in keys:
            u[k] = mock.sets[k]["u"]
            if parent[k] == "gaia":
                s = data.sets[k]
                sc = e["s_gaia"] * (1 + e["c_gaia"] * np.exp(-s["R"] / e["R_gaia"]))
                fld = rng.random(len(s["R"])) > frac[k]
                u[k] = np.where(fld[:, None], draw_field(s, sc, e["f_gaia"], rng), u[k])
        w = scaled(u)
        for i, (p, lo, hi, _n) in enumerate(PANELS):
            x = pick(w, p, lo, hi)
            H[i] = H[i] + np.histogram2d(x[:, 0], x[:, 1], bins)[0] / a.nmock
            M1[i].append([np.histogram(x[:, j], b1)[0] for j in (0, 1)])
            S[i].append(stats(x))
    for k in data.sets:  # draw_velocities replaces velocities in place
        data.sets[k] = dict(data.sets[k], u=real[k])

    rows = []
    ink, mute, line, blue, orange = "#0b0b0b", "#52514e", "#e1e0d9", "#2a78d6", "#eb6834"
    div = LinearSegmentedColormap.from_list("d", [blue, "#f1f0ec", orange])
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.edgecolor": mute,
            "xtick.color": mute,
            "ytick.color": mute,
            "axes.labelcolor": ink,
        }
    )
    fig, ax = plt.subplots(3, len(PANELS), figsize=(3.9 * len(PANELS), 11), constrained_layout=True)
    th = np.linspace(0, 2 * np.pi, 200)
    for i, (p, lo, hi, nm) in enumerate(PANELS):
        x = pick(obs, p, lo, hi)
        o, df = stats(x), pd.DataFrame(S[i])
        for q in df:
            rows.append(
                dict(
                    panel=nm,
                    quantity=q,
                    data=o[q],
                    model=df[q].mean(),
                    sd=df[q].std(),
                    z=(o[q] - df[q].mean()) / max(df[q].std(), 1e-9),
                )
            )
        n_mod = H[i].sum()
        rows.append(
            dict(
                panel=nm,
                quantity="n_stars",
                data=len(x),
                model=n_mod,
                sd=np.sqrt(n_mod),
                z=(len(x) - n_mod) / np.sqrt(n_mod),
            )
        )
        # significance of data - model in coarse cells, model scaled to the observed number
        h = np.histogram2d(x[:, 0], x[:, 1], bins)[0].reshape(16, 3, 16, 3).sum((1, 3))
        m = H[i].reshape(16, 3, 16, 3).sum((1, 3)) * len(x) / n_mod
        sig = np.where(m >= 3, (h - m) / np.sqrt(np.maximum(m, 1e-9)), np.nan)
        A = ax[0, i]
        A.scatter(x[:, 0], x[:, 1], s=2.5, lw=0, color=blue, alpha=0.35, rasterized=True)
        A.set_title(f"{nm} ({len(x):,} stars)", loc="left", color=ink, fontsize=10)
        im = ax[1, i].imshow(sig.T, origin="lower", extent=[-CUT, CUT, -CUT, CUT], cmap=div, vmin=-4, vmax=4)
        rows.append(
            dict(
                panel=nm,
                quantity="chi2_map",
                data=np.nansum(sig**2),
                model=np.isfinite(sig).sum() - 1,
                sd=np.nan,
                z=np.nan,
            )
        )
        for A in ax[:2, i]:
            A.plot(np.cos(th), np.sin(th), color=ink, lw=1)
            A.set_xlim(-CUT, CUT)
            A.set_ylim(-CUT, CUT)
            A.set_aspect("equal")
            A.set_xlabel("$v_R / v_{esc}(R)$")
        c = 0.5 * (b1[1:] + b1[:-1])
        mm = np.array(M1[i])
        for j, (col, lab) in enumerate(((blue, "radial"), (orange, "tangential"))):
            q = np.percentile(mm[:, j], [2.5, 97.5], axis=0)
            ax[2, i].fill_between(
                c,
                np.maximum(q[0], 0.3),
                np.maximum(q[1], 0.3),
                color=col,
                alpha=0.25,
                lw=0,
                label=f"model, {lab} (95%)",
            )
            hh = np.histogram(x[:, j], b1)[0]
            ax[2, i].plot(
                c, np.where(hh > 0, hh, np.nan), "o" if j == 0 else "s", ms=4, color=col, label=f"data, {lab}"
            )
        ax[2, i].set_yscale("log")
        ax[2, i].set_ylim(0.5, None)
        ax[2, i].set_xlabel("$v / v_{esc}(R)$")
        ax[2, i].grid(color=line, lw=0.6)
        ax[2, i].set_axisbelow(True)
        ax[2, i].spines[["top", "right"]].set_visible(False)
    for j, t in enumerate(("$v_T / v_{esc}(R)$", "$v_T / v_{esc}(R)$", "Stars per bin")):
        ax[j, 0].set_ylabel(t)
    ax[2, 0].legend(frameon=False, fontsize=7, loc="lower center")
    cb = fig.colorbar(im, ax=ax[1, :], shrink=0.8)
    cb.set_label("(data - model) / Poisson error")
    fig.suptitle(
        f"{display}: velocities in units of the local escape speed, {label} model ("
        + ", ".join(f"{k} = {v:g}" for k, v in par.items())
        + "). Circle: escape speed. Errors and field stars not removed.",
        x=0.01,
        ha="left",
        color=ink,
        fontsize=11,
    )
    stem = f"{cl}_velocity_map_{a.tag}_{label.lower().replace(' ', '').replace('-', '')}"
    out = os.path.join(ROOT, "figures", "fitstar", stem + ".png")
    fig.savefig(out, dpi=130, bbox_inches="tight")
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(ROOT, "data", "interim", stem + ".csv"), index=False)
    print(d.round(3).to_string())
    print("wrote", out)


if __name__ == "__main__":
    main()
