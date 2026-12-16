"""Figures and summary table for scripts/gaia_qualitative.py (docs/GAIA_QUALITATIVE.md)."""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gcdata as g  # noqa: E402
from gaia_qualitative import OUT, C, BEST, short  # noqa: E402

# Per-cluster inputs are always read from OUT (figures/gaia_qual/); the figures and summary
# go to FIGOUT, which is OUT for the original 15 clusters (default) and figures/gaia_qual_ext/
# for the extended sample (main(ext=True), docs/GAIA_QUALITATIVE.md section "extended sample").
FIGOUT = OUT

MODEL_STYLE = {"King W0=7": (C["king"], "-"), "King W0=9": (C["king"], ":"),
               "Michie W0=7 ra=5": (C["michie"], "-"), "CL tangential W0=7": (C["tang"], "-"),
               "Wilson-like g=2 W0=7": ("#00b894", "--"), "rotating King W0=7 (face-on)": (C["rot"], "-")}


def logfmt(fig):
    """Plain tick labels on log axes; labels at 1, 2, 5 when the axis spans less than 1.6 decades."""
    from matplotlib.ticker import NullFormatter, FuncFormatter, LogLocator
    for ax in fig.axes:
        for axis, sc in ((ax.xaxis, ax.get_xscale()), (ax.yaxis, ax.get_yscale())):
            if sc == "log":
                lo, hi = np.sort(axis.get_view_interval())
                if np.log10(hi / lo) < 1.6:
                    axis.set_major_locator(LogLocator(subs=(1, 2, 5)))
                axis.set_minor_formatter(NullFormatter())
                axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def rd(name, kind):
    """Read one per-cluster result table (kind = shape, tail, mass, pa, density); empty if missing."""
    f = os.path.join(OUT, f"{name}_{kind}.csv")
    if os.path.exists(f) and os.path.getsize(f) > 5:
        try:
            return pd.read_csv(f)
        except pd.errors.EmptyDataError:
            return pd.DataFrame()
    return pd.DataFrame()


def rjson(name):
    """Read the per-cluster result file, or None if the cluster was not analysed."""
    f = os.path.join(OUT, f"{name}_result.json")
    return json.load(open(f)) if os.path.exists(f) else None


def models():
    """Reference values measured on model samples with the same estimators; empty if missing."""
    f = os.path.join(OUT, "model_ref.csv")
    return pd.read_csv(f) if os.path.exists(f) else pd.DataFrame()


def wmean(y, e):
    """Error-weighted mean of y, its error, and the reduced chi^2 of the scatter about it."""
    m = np.isfinite(y) & np.isfinite(e) & (e > 0)
    if m.sum() == 0:
        return np.nan, np.nan, np.nan
    w = 1 / e[m] ** 2
    mu = np.sum(w * y[m]) / w.sum()
    chi = np.sum(w * (y[m] - mu) ** 2) / max(m.sum() - 1, 1)
    return mu, 1 / np.sqrt(w.sum()), chi


# ------------------------------------------------------------------ 1. shape
def fig_shape(names, mod):
    """shape_kurtosis.png: are the velocity distributions peaked or flat-topped compared with a Gaussian?

    Two panels per cluster (v_R above v_T): excess kurtosis against radius, with three tests of its
    robustness (no field term, errors x 1.3, bright stars only) and model curves.
    """
    n = len(names)
    nc = 3
    nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr * 2, nc, figsize=(11, 3.0 * nr * 2 / 1.25), sharex=True)
    for i, name in enumerate(names):
        sh = rd(name, "shape")
        r, c = divmod(i, nc)
        for j, comp in enumerate(("R", "T")):
            ax = axs[2 * r + j, c]
            ax.axhline(0, color="#bbbbbb", lw=0.8)
            for lab, (col, ls) in MODEL_STYLE.items():
                mm = mod[mod.model == lab]
                if len(mm):
                    ax.plot(mm.R_Rh, mm[f"kgg{comp}"], color=col, ls=ls, lw=1,
                            label=lab if (i == 0 and j == 0) else None)
            if len(sh):
                s1 = sh[sh.err_scale.astype(str) == "1.0"]
                s3 = sh[sh.err_scale.astype(str) == "1.3"]
                inn = ~s1.outer.astype(bool)
                ax.errorbar(s1.R_rh[inn], s1[f"kgg{comp}"][inn], s1[f"e_kgg{comp}"][inn], fmt="o", color=C["gaia"],
                            ms=4, label="data: cluster + field fit" if (i == 0 and j == 0) else None)
                ax.errorbar(s1.R_rh[~inn], s1[f"kgg{comp}"][~inn], s1[f"e_kgg{comp}"][~inn], fmt="o", color=C["gaia"],
                            ms=4, mfc="none", label=r"same, beyond 0.6 $r_t$" if (i == 0 and j == 0) else None)
                ax.plot(s1.R_rh * 1.04, s1[f"kgg{comp}_naive"], "s", color=C["naive"], ms=3, mfc="none",
                        label="test: likely members only, no field" if (i == 0 and j == 0) else None)
                ax.plot(s3.R_rh * 0.96, s3[f"kgg{comp}"], "^", color=C["e13"], ms=4,
                        label="test: errors × 1.3" if (i == 0 and j == 0) else None)
                if f"kgg{comp}_bright" in s1:
                    ax.plot(s1.R_rh * 1.08, s1[f"kgg{comp}_bright"], "d", color=C["bright"], ms=3,
                            label="test: G < 18 only" if (i == 0 and j == 0) else None)
            ax.set_xscale("log")
            ax.set_ylim(-1.0, 1.2)
            ax.set_ylabel(f"excess kurtosis of $v_{comp}$")
            if j == 0:
                ax.set_title(short(name), fontsize=10)
            if 2 * r + j == 2 * nr - 1:
                ax.set_xlabel("projected radius $R/r_h$")
    for k in range(n, nr * nc):
        r, c = divmod(k, nc)
        axs[2 * r, c].axis("off")
        axs[2 * r + 1, c].axis("off")
    fig.legend(loc="upper center", ncol=5, fontsize=8, bbox_to_anchor=(0.5, 1.03))
    fig.suptitle("Shape of the proper-motion distribution: error-deconvolved excess kurtosis "
                 "(0 = Gaussian; > 0 peaked with long wings; < 0 flat-topped)", y=1.045, fontsize=10)
    fig.tight_layout()
    logfmt(fig)
    fig.savefig(os.path.join(FIGOUT, "shape_kurtosis.png"), bbox_inches="tight")
    plt.close(fig)


def fig_shape_stack(names, mod):
    """shape_kurtosis_all.png: the same kurtosis for all clusters together, and the difference T - R."""
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
    cm = plt.get_cmap("tab20")
    for i, name in enumerate(names):
        sh = rd(name, "shape")
        if not len(sh):
            continue
        s1 = sh[sh.err_scale.astype(str) == "1.0"]
        good = (s1.e_kggR < 0.4) & ~s1.outer.astype(bool)
        col = cm(i % 20)
        axs[0].errorbar(s1.R_rh[good], s1.kggR[good], s1.e_kggR[good], fmt="o-", ms=3, lw=0.6, color=col, label=short(name))
        axs[1].errorbar(s1.R_rh[good], s1.kggT[good], s1.e_kggT[good], fmt="o-", ms=3, lw=0.6, color=col)
        axs[2].errorbar(s1.R_rh[good], s1.kggT[good] - s1.kggR[good], np.hypot(s1.e_kggT, s1.e_kggR)[good], fmt="o-",
                        ms=3, lw=0.6, color=col)
    for lab, (col, ls) in MODEL_STYLE.items():
        mm = mod[mod.model == lab]
        if len(mm):
            axs[0].plot(mm.R_Rh, mm.kggR, color=col, ls=ls, lw=1.6)
            axs[1].plot(mm.R_Rh, mm.kggT, color=col, ls=ls, lw=1.6, label=lab)
            axs[2].plot(mm.R_Rh, mm.kggT - mm.kggR, color=col, ls=ls, lw=1.6)
    for ax, t in zip(axs, ("excess kurtosis of $v_R$", "excess kurtosis of $v_T$ (about the mean)",
                           "tangential minus radial kurtosis")):
        ax.axhline(0, color="#bbbbbb", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlabel("projected radius $R/r_h$")
        ax.set_title(t, fontsize=10)
        ax.set_ylim(-1.0, 1.2)
    axs[0].legend(fontsize=7, ncol=2)
    axs[1].legend(fontsize=7)
    fig.tight_layout()
    logfmt(fig)
    fig.savefig(os.path.join(FIGOUT, "shape_kurtosis_all.png"), bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ 2. tilt / v_R / h3
def fig_tilt(names):
    """tilt_vR_h3.png: null tests (tilt and mean v_R should vanish) and the skewness h3 of v_T."""
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.6))
    cm = plt.get_cmap("tab20")
    for i, name in enumerate(names):
        sh = rd(name, "shape")
        if not len(sh):
            continue
        s1 = sh[sh.err_scale.astype(str) == "1.0"]
        col = cm(i % 20)
        s = np.sqrt(0.5 * (s1.sR_g ** 2 + s1.sT_g ** 2))
        axs[0].errorbar(s1.R_rh, s1.rho, s1.e_rho, fmt="o-", ms=3, lw=0.6, color=col, label=short(name))
        axs[1].errorbar(s1.R_rh, s1.mR_g / s, s1.e_mR_g / s, fmt="o-", ms=3, lw=0.6, color=col)
        axs[2].errorbar(s1.R_rh, s1.h3T * np.sign(s1.mT_g), s1.e_h3T, fmt="o-", ms=3, lw=0.6, color=col)
        axs[2].plot(s1.R_rh, s1.h3R, "x", color=col, ms=4)
    for ax, t in zip(axs, ("tilt: correlation of $v_R$ and $v_T$ (test: 0)",
                           r"expansion: $\langle v_R\rangle/\sigma$ (test: 0)",
                           r"skewness $h_3$: $v_T$ along the rotation (dots); $v_R$ (crosses; test: 0)")):
        ax.axhline(0, color="#bbbbbb", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlabel("projected radius $R/r_h$")
        ax.set_title(t, fontsize=10)
    axs[0].set_ylim(-0.25, 0.25)
    axs[2].set_ylim(-0.25, 0.25)
    axs[0].legend(fontsize=7, ncol=2)
    fig.tight_layout()
    logfmt(fig)
    fig.savefig(os.path.join(FIGOUT, "tilt_vR_h3.png"), bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ 3. tails
def fig_tail(names):
    """tail_escapers.png: stars near or above the escape speed against radius, compared with the number
    expected from a Gaussian of the local dispersion.
    """
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
    cm = plt.get_cmap("tab20")
    for i, name in enumerate(names):
        t = rd(name, "tail")
        if not len(t):
            continue
        col = cm(i % 20)
        ok = t.n_mem > 50
        t = t[ok]
        axs[0].plot(t.R_rt, t.vJ_over_sig, "o-", ms=3, lw=0.8, color=col, label=short(name))
        fo = (t.N_J - t.Nf_J) / t.n_mem
        fg = t["Ng_J_e1.0"] / t.n_mem
        eo = np.sqrt(t.N_J + (0.1 * t.Nf_J) ** 2) / t.n_mem
        axs[1].errorbar(t.R_rt, fo, eo, fmt="o", ms=4, color=col)
        axs[1].plot(t.R_rt, fg, "-", color=col, lw=0.8)
        axs[1].plot(t.R_rt, t["Ng_J_e1.3"] / t.n_mem, ":", color=col, lw=0.8)
        u = t[np.isfinite(t.N_U)]
        fu = (u.N_U - u.Nf_U) / u.n_mem
        eu = np.sqrt(u.N_U + (0.1 * u.Nf_U) ** 2) / u.n_mem
        axs[2].errorbar(u.R_rt, fu, eu, fmt="o", ms=4, color=col)
        axs[2].plot(u.R_rt, u["Ng_U_e1.0"] / u.n_mem, "-", color=col, lw=0.8)
    axs[0].set_yscale("log")
    axs[0].set_ylabel(r"escape speed / dispersion at the same radius")
    axs[1].set_ylabel("fraction of members")
    axs[2].set_ylabel("fraction of members")
    axs[0].set_title("speed needed to reach the tidal boundary", fontsize=9)
    axs[1].set_title("stars with energy above the tidal boundary\n(points: data minus field; lines: Gaussian; dotted: errors × 1.3)", fontsize=9)
    axs[2].set_title("stars unbound even without tides\n(points: data minus field; lines: Gaussian)", fontsize=9)
    axs[1].set_yscale("symlog", linthresh=1e-3)
    axs[2].set_yscale("symlog", linthresh=1e-3)
    for ax in axs:
        ax.set_xscale("log")
        ax.set_xlabel("projected radius $R/r_t$")
    axs[0].legend(fontsize=7, ncol=2)
    fig.tight_layout()
    logfmt(fig)
    fig.savefig(os.path.join(FIGOUT, "tail_escapers.png"), bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ 4. mass
def fig_mass(names):
    """mass_dependence.png: dispersion of each stellar class against its mean mass (energy equipartition)."""
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    cm = plt.get_cmap("tab20")
    rows = []
    for i, name in enumerate(names):
        ms = rd(name, "mass")
        if not len(ms):
            continue
        col = cm(i % 20)
        for zi, ax in enumerate(axs):
            d = ms[(ms.zone == zi) & (ms.err_scale == 1.0) & ms.cls.isin(["giants", "SGB/TO", "MS1", "MS2"])]
            d3 = ms[(ms.zone == zi) & (ms.err_scale == 1.3) & ms.cls.isin(["giants", "SGB/TO", "MS1", "MS2"])]
            if len(d) < 2:
                continue
            ref = d[d.cls == "giants"].k.values
            if not len(ref):
                continue
            ax.errorbar(d.m, d.k / ref[0], d.e_k / ref[0], fmt="o-", ms=3, lw=0.8, color=col,
                        label=short(name) if zi == 0 else None)
            ax.plot(d3.m, d3.k / ref[0], ":", color=col, lw=0.8)
            b = ms[(ms.zone == zi) & (ms.err_scale == 1.0) & (ms.cls == "BSS")]
            if len(b):
                ax.errorbar(1.15 + 0.01 * i, b.k.values[0] / ref[0], b.e_k.values[0] / ref[0], fmt="*", ms=7,
                            color=col)
    mm = np.linspace(0.55, 1.3, 50)
    for ax, t in zip(axs, ("inner zone (crowding limit to $3\\,r_h$)", "outer zone ($3\\,r_h$ to $0.5\\,r_t$)")):
        for eta, ls in ((0.5, "--"), (0.2, ":")):
            ax.plot(mm, (mm / 0.85) ** -eta, color="#444444", ls=ls, lw=1, label=rf"$\sigma\propto m^{{-{eta}}}$")
        ax.axhline(1, color="#bbbbbb", lw=0.8)
        ax.set_xlabel(r"mean stellar mass of the class [$M_\odot$]" + "\n(star symbols: blue stragglers, drawn at 1.15 and above)")
        ax.set_ylabel(r"$\sigma$ / $\sigma$ of the giants")
        ax.set_title(t + "; dotted: errors × 1.3", fontsize=10)
        ax.set_ylim(0.75, 1.3)
    h, lab = axs[0].get_legend_handles_labels()
    axs[1].legend(h, lab, fontsize=7, loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.tight_layout()
    logfmt(fig)
    fig.savefig(os.path.join(FIGOUT, "mass_dependence.png"), bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ 5. position angles
def fig_pa(names):
    """position_angles.png: orientation of flattening and dispersion maximum against the Galactic centre,
    orbit and rotation axes. Only signals above about 3 sigma are drawn.
    """
    fig, ax = plt.subplots(figsize=(9, 0.42 * len(names) + 1.2))
    ylab = []
    for i, name in enumerate(names):
        r = rjson(name)
        if r is None:
            continue
        y = len(names) - i
        ylab.append((y, short(name)))
        d = r["dirs"]
        mk = lambda pa, m, col, lab, ms=7, mfc=None: ax.plot(pa % 180, y, m, color=col, ms=ms,
                                                            mfc=mfc or col, label=lab if i == 0 else None)
        mk(d["PA_GC"], "o", "#444444", "to Galactic centre", mfc="none")
        mk(d["PA_orbit"], ">", "#00b894", "direction of the orbit on the sky")
        mk(d["PA_NGP"] + 90, "|", "#999999", "Galactic plane", ms=10)
        if r["los_rot"].get("A") and r["los_rot"]["A"] > 3 * (r["los_rot"]["e_A"] or 1):
            mk(r["los_rot"]["PA0"] + 90, "s", C["rot"], "kinematic major axis (line-of-sight rotation)")
        for zi, z in r["pa"].items():
            ct = z["counts"]
            sigm = 2 * ct["e_dist"]
            if ct["distortion"] > 3 * ct["e_dist"]:
                mk(ct["PA"], "D" if zi == "0" else "d", C["gaia"], f"member major axis, {'inner' if zi == '0' else 'outer'} zone",
                   mfc=C["gaia"] if zi == "0" else "none")
            f = z.get("field", {})
            if f and f.get("distortion", 0) > 3 * f.get("e_dist", 1):
                mk(f["PA"], "x", "#ec4647", "field-star elongation (null test)")
            s = z["sig"]
            if s["p_2"] < 0.003:
                mk(s["PA2"], "*", C["tang"] if zi == "0" else C["michie"], f"dispersion maximum, {'inner' if zi == '0' else 'outer'} zone", ms=9)
    ax.set_yticks([y for y, _ in ylab])
    ax.set_yticklabels([l for _, l in ylab])
    ax.set_xlim(0, 180)
    ax.set_xlabel("position angle [deg, from north through east], modulo 180")
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3)
    ax.set_title(r"Is the structure aligned with the orbit or the Galaxy? (only signals above $3\sigma$ are drawn)", fontsize=10)
    fig.tight_layout()
    logfmt(fig)
    fig.savefig(os.path.join(FIGOUT, "position_angles.png"), bbox_inches="tight")
    plt.close(fig)


def fig_pa_detail(names):
    """pa_sectors.png: dispersion and star counts in 45-degree sectors, normalised to their mean."""
    names = [n for n in names if len(rd(n, "pa"))]
    nc = 3
    nr = int(np.ceil(len(names) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(11, 2.6 * nr), sharex=True)
    axs = np.atleast_2d(axs)
    for i, name in enumerate(names):
        ax = axs[divmod(i, nc)]
        d = rd(name, "pa")
        for zi, col in ((0, C["tang"]), (1, C["michie"])):
            z = d[d.zone == zi]
            if not len(z):
                continue
            ax.errorbar(z.PA, z.k / np.average(z.k, weights=z.e_k ** -2), z.e_k / z.k.mean(), fmt="o-", color=col,
                        ms=3, lw=0.8, label=f"{'inner' if zi == 0 else 'outer'} zone: dispersion" if i == 0 else None)
            nm = z.n_mem / z.n_mem.mean()
            ax.plot(z.PA, 1 + 0.5 * (nm - 1), "s:", color=col, ms=3, mfc="none", lw=0.6,
                    label=f"{'inner' if zi == 0 else 'outer'} zone: star counts (deviation halved)" if i == 0 else None)
        r = rjson(name)
        ax.axvline(r["dirs"]["PA_GC"] % 360, color="#444444", lw=0.8, ls="--")
        ax.axvline(r["dirs"]["PA_orbit"] % 360, color="#00b894", lw=0.8)
        ax.set_title(short(name), fontsize=10)
        ax.set_ylim(0.8, 1.2)
        ax.set_xlim(0, 360)
    for k in range(len(names), nr * nc):
        axs[divmod(k, nc)].axis("off")
    for ax in axs[-1]:
        ax.set_xlabel("position angle [deg]")
    for ax in axs[:, 0]:
        ax.set_ylabel("value / mean")
    fig.legend(loc="upper center", ncol=4, fontsize=8, bbox_to_anchor=(0.5, 1.02))
    fig.suptitle("Dispersion and star counts in 45° sectors, relative to their mean (dashed: direction of the Galactic centre; "
                 "green: direction of the orbit)",
                 y=1.05, fontsize=10)
    fig.tight_layout()
    logfmt(fig)
    fig.savefig(os.path.join(FIGOUT, "pa_sectors.png"), bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ 6. outskirts
def king62(R, rc, rt):
    """King (1962) surface-density profile with core radius rc and tidal radius rt; NaN beyond rt."""
    R = np.asarray(R, float)
    a = 1 / np.sqrt(1 + (R / rc) ** 2) - 1 / np.sqrt(1 + (rt / rc) ** 2)
    return np.where(R < rt, a ** 2, np.nan)


def fig_density(names):
    """outskirts_density.png: member surface density against the King (1962) profile with catalogue radii.

    The King curve is scaled to the data between max(crowding limit, 2 r_h) and 0.25 r_t. Returns (and
    writes to outskirts_excess.csv) the observed and King counts beyond 0.5 r_t.
    """
    nc = 4
    nr = int(np.ceil(len(names) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(13, 2.8 * nr), sharex=True)
    axs = np.atleast_2d(axs)
    rows = []
    for i, name in enumerate(names):
        ax = axs[divmod(i, nc)]
        de = rd(name, "density")
        if not len(de):
            continue
        p = g.cluster_params(name)
        rgm = rjson(name)["R_gmin"]
        x = de.R_rt.values
        ok = de.Sigma > 0
        ax.errorbar(x[ok], de.Sigma[ok], de.e_Sigma[ok], fmt="o", ms=3, color=C["gaia"])
        up = ~ok
        ax.plot(x[up], 2 * de.e_Sigma[up], "v", color=C["gaia"], ms=3, mfc="none")
        RR = np.geomspace(x.min(), 1.0, 200) * p["rt_arcmin"]
        k = king62(RR, p["rc_arcmin"], p["rt_arcmin"])
        # normalise King (1962, catalogue r_c, r_t) to the data between max(R_gmin, 2 r_h) and 0.25 r_t
        sel = (de.R >= max(rgm, 2 * p["rhl_arcmin"])) & (de.R <= 0.25 * p["rt_arcmin"]) & ok
        if sel.sum() >= 2:
            kk = king62(de.R[sel], p["rc_arcmin"], p["rt_arcmin"])
            s = np.exp(np.mean(np.log(de.Sigma[sel] / kk)))
            ax.plot(RR / p["rt_arcmin"], s * k, color=C["king"], lw=1)
            # excess beyond 0.5 r_t
            for lo, hi, lab in ((0.5, 0.8, "0.5-0.8"), (0.8, 1.3, "0.8-1.3"), (1.3, 10, ">1.3")):
                m = (de.R_rt >= lo) & (de.R_rt < hi)
                if m.sum():
                    area = np.pi * (de.r1[m] ** 2 - de.r0[m] ** 2)
                    nobs = float(np.sum(de.n_mem[m]))
                    en = float(np.sqrt(np.sum(de.e_n_mem[m] ** 2)))
                    nk = float(np.nansum(s * king62(de.R[m], p["rc_arcmin"], p["rt_arcmin"]) * area))
                    rows.append(dict(name=name, range=lab, n_obs=nobs, e_n=en, n_king=nk,
                                     n_tot=float(np.sum(de.n_mem[de.n_mem > 0]))))
        ax.axvline(1, color="#bbbbbb", lw=0.8)
        ax.axvline(rgm / p["rt_arcmin"], color="#ec4647", lw=0.6, ls=":")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(short(name), fontsize=10)
        lo = np.nanmin(de.Sigma[ok]) if ok.any() else 1e-3
        ax.set_ylim(max(lo * 0.3, 1e-4), np.nanmax(de.Sigma) * 3)
    for k in range(len(names), nr * nc):
        axs[divmod(k, nc)].axis("off")
    for ax in axs[-1]:
        ax.set_xlabel("projected radius $R/r_t$")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"members per arcmin$^2$ (G < 19)")
    fig.suptitle("Member surface density, field subtracted (points; triangles: upper limits), and the King (1962) profile with "
                 "catalogue $r_c$ and $r_t$ (line). Dotted red: Gaia crowding limit", y=1.01, fontsize=10)
    fig.tight_layout()
    logfmt(fig)
    fig.savefig(os.path.join(FIGOUT, "outskirts_density.png"), bbox_inches="tight")
    plt.close(fig)
    out = pd.DataFrame(rows)
    g.save_csv(out, os.path.join(FIGOUT, "outskirts_excess.csv"))
    return out


# ------------------------------------------------------------------ summary table
def summary(names):
    """One row per cluster with the averaged results of every analysis; written to summary_table.csv
    and summary.json.
    """
    rows = []
    for name in names:
        r = rjson(name)
        if r is None:
            continue
        o = dict(name=name, short=short(name))
        sh = rd(name, "shape")
        if len(sh):
            s1 = sh[sh.err_scale.astype(str) == "1.0"]
            s3 = sh[sh.err_scale.astype(str) == "1.3"]
            inn = ~s1.outer.astype(bool)
            for zlab, sel in (("in", (s1.R_rh < 3) & inn), ("out", (s1.R_rh >= 3) & inn)):
                for comp in ("R", "T"):
                    mu, e, chi = wmean(s1[f"kgg{comp}"][sel].values, s1[f"e_kgg{comp}"][sel].values)
                    o[f"k{comp}_{zlab}"], o[f"e_k{comp}_{zlab}"], o[f"chi_k{comp}_{zlab}"] = mu, e, chi
                    sel3 = ((s3.R_rh < 3) if zlab == "in" else (s3.R_rh >= 3)) & ~s3.outer.astype(bool)
                    mu3, _, _ = wmean(s3[f"kgg{comp}"][sel3].values, s3[f"e_kgg{comp}"][sel3].values)
                    o[f"k{comp}_{zlab}_e13"] = mu3
                    mun, _, _ = wmean(s1[f"kgg{comp}_naive"][sel].values, s1[f"e_kgg{comp}_naive"][sel].values)
                    o[f"k{comp}_{zlab}_naive"] = mun
                    mum, em, _ = wmean(s1[f"kmom{comp}"][sel].values, s1[f"e_kmom{comp}"][sel].values)
                    o[f"k{comp}_{zlab}_mom"], o[f"e_k{comp}_{zlab}_mom"] = mum, em
                    mug, eg, _ = wmean(s1[f"k{comp}"][sel].values, s1[f"e_k{comp}"][sel].values)
                    o[f"k{comp}_{zlab}_gc"] = mug
                o[f"h3T_{zlab}"] = wmean((s1.h3T * np.sign(s1.mT_g))[sel].values, s1.e_h3T[sel].values)[0]
                o[f"e_h3T_{zlab}"] = wmean((s1.h3T * np.sign(s1.mT_g))[sel].values, s1.e_h3T[sel].values)[1]
                o[f"h3R_{zlab}"] = wmean(s1.h3R[sel].values, s1.e_h3R[sel].values)[0]
                o[f"e_h3R_{zlab}"] = wmean(s1.h3R[sel].values, s1.e_h3R[sel].values)[1]
                o[f"vT_sig_{zlab}"] = float(np.nanmedian((s1.mT_g / np.sqrt(0.5 * (s1.sR_g ** 2 + s1.sT_g ** 2)))[sel]))
            so = s1[s1.outer.astype(bool)]
            if len(so):
                o["kR_beyond"], o["e_kR_beyond"], o["kT_beyond"], o["e_kT_beyond"] = (
                    so.kggR.values[0], so.e_kggR.values[0], so.kggT.values[0], so.e_kggT.values[0])
                o["R_rt_beyond"] = so.R_rt.values[0]
            mu, e, chi = wmean(s1.rho.values, s1.e_rho.values)
            o["rho"], o["e_rho"], o["chi_rho"] = mu, e, chi
            o["n_shape_bins"] = int(len(s1))
            o["R_rh_range"] = f"{s1.R_rh.min():.1f}-{s1.R_rh.max():.1f}"
        t = rd(name, "tail")
        if len(t):
            tin = t[(t.R_rt < 0.6) & (t.n_mem > 50)]
            for lab in ("J", "U"):
                if len(tin):
                    o[f"N_{lab}"] = float(np.nansum(tin[f"N_{lab}"]))
                    o[f"Nf_{lab}"] = float(np.nansum(tin[f"Nf_{lab}"]))
                    o[f"Ng_{lab}"] = float(np.nansum(tin[f"Ng_{lab}_e1.0"]))
                    o[f"Ng13_{lab}"] = float(np.nansum(tin[f"Ng_{lab}_e1.3"]))
            o["n_mem_tail"] = float(tin.n_mem.sum()) if len(tin) else np.nan
        mi = r.get("mass_info", {})
        for k, v in mi.items():
            if k.startswith("eta"):
                o[k], o["e_" + k] = v
        ms = rd(name, "mass")
        if len(ms):
            for zi in (0, 1):
                b = ms[(ms.zone == zi) & (ms.err_scale == 1.0)]
                gi = b[b.cls == "giants"]
                bs = b[b.cls == "BSS"]
                if len(gi) and len(bs):
                    o[f"bss_ratio_z{zi}"] = bs.k.values[0] / gi.k.values[0]
                    o[f"e_bss_ratio_z{zi}"] = bs.e_k.values[0] / gi.k.values[0]
                    o[f"n_bss_z{zi}"] = int(bs.n_mem.values[0])
                gb, gf = b[b.cls == "giants_b"], b[b.cls == "giants_f"]
                if len(gb) and len(gf):
                    o[f"null_giants_z{zi}"] = gf.k.values[0] / gb.k.values[0]
                    o[f"e_null_giants_z{zi}"] = np.hypot(gf.e_k.values[0], gb.e_k.values[0]) / gb.k.values[0]
        for zi, z in r["pa"].items():
            o[f"cnt_eps_z{zi}"] = z["counts"]["eps"]
            o[f"cnt_sig_z{zi}"] = z["counts"]["distortion"] / z["counts"]["e_dist"]
            o[f"cnt_PA_z{zi}"] = z["counts"]["PA"]
            o[f"fld_sig_z{zi}"] = (z["field"]["distortion"] / z["field"]["e_dist"]) if z.get("field") else np.nan
            o[f"fld_PA_z{zi}"] = z["field"].get("PA") if z.get("field") else np.nan
            o[f"sig_m2_A_z{zi}"] = z["sig"]["A2"] / z["sig"]["a0"]
            o[f"sig_m2_p_z{zi}"] = z["sig"]["p_2"]
            o[f"sig_m2_PA_z{zi}"] = z["sig"]["PA2"]
            o[f"sig_m1_A_z{zi}"] = z["sig"]["A1"] / z["sig"]["a0"]
            o[f"sig_m1_p_z{zi}"] = z["sig"]["p_1"]
            o[f"sig_m1_PA_z{zi}"] = z["sig"]["PA1"]
            o[f"sig_chi2res_z{zi}"] = z["sig"]["chi2_red_res"]
            o[f"z{zi}_rh"] = f"{z['z0_rh']:.1f}-{z['z1_rh']:.1f}"
        o.update({k: v for k, v in r["dirs"].items()})
        o["los_PA0"] = r["los_rot"].get("PA0")
        o["los_A_sig"] = (r["los_rot"]["A"] / r["los_rot"]["e_A"]) if r["los_rot"].get("A") else np.nan
        rows.append(o)
    df = pd.DataFrame(rows)
    g.save_csv(df, os.path.join(FIGOUT, "summary_table.csv"))
    json.dump(df.to_dict(orient="records"), open(os.path.join(FIGOUT, "summary.json"), "w"), indent=1, default=float)
    return df


def main(ext=False):
    """Draw all figures and the summary. ext=True: all clusters, output in figures/gaia_qual_ext/."""
    global FIGOUT
    sample = g.SURVEY
    if ext:
        FIGOUT = os.path.join(g.ROOT, "figures", "gaia_qual_ext")
        os.makedirs(FIGOUT, exist_ok=True)
        sample = g.SURVEY + g.SURVEY2 + g.SURVEY3
    names = [n for n in sample if rjson(n) is not None]
    mod = models()
    best = [n for n in BEST if n in names]
    fig_shape(best, mod)
    fig_shape_stack(names, mod)
    fig_tilt(names)
    fig_tail(names)
    fig_mass(names)
    fig_pa(names)
    fig_pa_detail(best)
    ex = fig_density(names)
    df = summary(names)
    pd.set_option("display.width", 250)
    print(df.round(3).T.to_string())
    print(ex.round(1).to_string())


if __name__ == "__main__":
    main(ext="--ext" in sys.argv[1:])
