"""Re-test the POPULATION.md section 4 hint on the extended sample: among slow rotators,
anisotropy (rotation-inclusive t) tracks Roche filling r_h,m / r_J(pericentre).

Usage:  PYTHONPATH=. .venv/Scripts/python scripts/survey_ext_filling.py

Inputs:  figures/survey_ext/survey_table.csv     (survey_compare.py --all --out figures/survey_ext)
         figures/population/population_table.csv (population_context.py: r_h,m/r_J(peri) etc.
                                                  for every catalogue GC, unchanged)
Outputs: figures/survey_ext/filling_check.csv    one row per cluster
         figures/survey_ext/filling_check.json   Spearman tests (original 15, new, all)
         figures/survey_ext/f_aniso_vs_filling_ext.png
Definitions as in population_context.py: t13 = rotation-inclusive t at 1-3 r_h (HST
about-mean ratio where Gaia does not reach 1-3 r_h), mean t = mean of t13 and t(3-8 r_h),
slow rotator = Gaia v_T/sigma at ~r_h < 0.3.
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gcdata as g  # noqa: E402

OUT = os.path.join(g.ROOT, "figures", "survey_ext")
ORIG = {g.canonical_name(n) for n in g.SURVEY}


def main():
    """Repeat the anisotropy against Roche-filling test on the extended sample.

    Writes filling_check.csv and the correlations for the original, new and combined samples, and draws
    f_aniso_vs_filling_ext.png.
    """
    s = pd.read_csv(os.path.join(OUT, "survey_table.csv"))
    pop = pd.read_csv(os.path.join(g.ROOT, "figures", "population", "population_table.csv"))
    df = s.merge(pop[["name", "rh_rJ_peri", "rh_rt", "logNrelax", "r_peri", "logM", "ecc"]], on="name", how="left").copy()
    df["t13"] = df["tot_1-3"].fillna(df["ratio_1-3"])
    df["et13"] = df["e_tot_1-3"].fillna(df["e_ratio_1-3"])
    df["tmean"] = df[["t13", "tot_3-8"]].mean(axis=1)
    df["sample"] = np.where(df.name.isin(ORIG), "original15", "new")
    df["slow"] = df["vsig_rh"] < 0.3
    # robustness: a rotator seen nearly edge-on has small plane-of-sky v_T but a large LOS
    # amplitude (NGC 2808, M13). "slow3d": also LOS A/sigma_0 < 0.3, with v_rot ~ hypot of both
    df["losA_sig0"] = df["los_A"] / df["sig0"]
    df["vrot3d"] = np.hypot(df["vsig_rh"], df["losA_sig0"].fillna(0))
    df["slow3d"] = df["vrot3d"] < 0.3
    cols = ["name", "display", "sample", "vsig_rh", "e_vsig_rh", "slow", "losA_sig0", "vrot3d", "slow3d", "t13", "et13", "tot_3-8", "e_tot_3-8",
            "tmean", "rh_rJ_peri", "rh_rt", "logNrelax", "r_peri", "ecc", "logM"]
    g.save_csv(df[cols], os.path.join(OUT, "filling_check.csv"))
    res = {}
    for lab, sel in (("original15_slow", df.slow & (df["sample"] == "original15")),
                     ("new_slow", df.slow & (df["sample"] == "new")),
                     ("all_slow", df.slow), ("all", np.ones(len(df), bool)),
                     ("all_fast", ~df.slow & df.vsig_rh.notna()),
                     ("original15_slow3d", df.slow3d & (df["sample"] == "original15")),
                     ("new_slow3d", df.slow3d & (df["sample"] == "new")), ("all_slow3d", df.slow3d)):
        for x in ("rh_rJ_peri", "rh_rt", "logNrelax", "r_peri"):
            m = sel & df[x].notna() & df.tmean.notna()
            if m.sum() >= 4:
                r, p = stats.spearmanr(df.loc[m, x], df.loc[m, "tmean"])
                res[f"{lab}:{x}"] = dict(rho=float(r), p=float(p), N=int(m.sum()))
    json.dump(res, open(os.path.join(OUT, "filling_check.json"), "w"), indent=1)
    print(df[cols].round(3).to_string())
    print(json.dumps(res, indent=1))

    fig, ax = plt.subplots(figsize=(8.5, 6))
    for smp, mk in (("original15", "o"), ("new", "D")):
        for slow, fc in ((True, None), (False, "none")):
            d = df[(df["sample"] == smp) & (df.slow == slow)]
            col = "#257de0" if smp == "original15" else "#ec4647"
            ax.errorbar(d.rh_rJ_peri, d.tmean, yerr=d.et13, fmt=mk, ms=6, color=col,
                        mfc=col if slow else "none", ecolor="#bbbbbb", lw=0.8,
                        label=f"{'first sample' if smp == 'original15' else 'new clusters'}, "
                              f"{'slow rotators (v/σ < 0.3)' if slow else 'rotators (v/σ ≥ 0.3)'}")
    for _, r in df.iterrows():
        name = r["display"].split(" (")[0]
        # labels go to the upper right of the point, except where they would cover each other
        dx, dy, ha = {"M2": (5, -11, "left"), "NGC 6352": (-4, -13, "right"), "M107": (6, -9, "left"),
                      "M10": (-6, 2, "right"), "ω Cen": (-6, 4, "right"), "NGC 288": (-6, -10, "right"),
                      "M92": (-6, -3, "right"), "M12": (5, -10, "left")}.get(name, (4, 4, "left"))
        ax.annotate(name, (r.rh_rJ_peri, r.tmean), xytext=(dx, dy), ha=ha, textcoords="offset points", fontsize=7.5)
    ax.axhline(1, c="k", lw=0.6)
    ax.set_xscale("log")
    ticks = [0.05, 0.07, 0.1, 0.15, 0.2, 0.3]
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.set_xticks([], minor=True)
    ax.set_xlabel(r"tidal filling: half-mass radius / Jacobi radius at pericentre, $r_{h,m}/r_J$")
    ax.set_ylabel(r"mean $\sqrt{\sigma_T^2+\langle v_T\rangle^2}\,/\,\sigma_R$ at 1–8 $r_h$   (< 1 radial, > 1 tangential)")
    q = [res.get(f"{k}:rh_rJ_peri", {}) for k in ("original15_slow", "new_slow", "all_slow")]
    ax.set_title("Rank correlation of anisotropy with tidal filling, slow rotators only\n" + "; ".join(
        f"{lab} {r.get('rho', np.nan):+.2f} (p = {r.get('p', np.nan):.3f}, N = {r.get('N', 0)})"
        for lab, r in zip(("first sample", "new", "all"), q)), fontsize=8.5)
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "f_aniso_vs_filling_ext.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
