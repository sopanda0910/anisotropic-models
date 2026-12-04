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

    fig, ax = plt.subplots(figsize=(7.5, 5))
    for smp, mk in (("original15", "o"), ("new", "D")):
        for slow, fc in ((True, None), (False, "none")):
            d = df[(df["sample"] == smp) & (df.slow == slow)]
            col = "#257de0" if smp == "original15" else "#ec4647"
            ax.errorbar(d.rh_rJ_peri, d.tmean, yerr=d.et13, fmt=mk, ms=6, color=col,
                        mfc=col if slow else "none", ecolor="#bbbbbb", lw=0.8,
                        label=f"{'original 15' if smp == 'original15' else 'new'}, "
                              f"{'slow (v/σ<0.3)' if slow else 'rotator (v/σ≥0.3)'}")
    for _, r in df.iterrows():
        ax.annotate(r["display"].split(" (")[0], (r.rh_rJ_peri, r.tmean), xytext=(3, 3),
                    textcoords="offset points", fontsize=6.5)
    ax.axhline(1, c="k", lw=0.6)
    ax.set_xscale("log")
    ax.set_xlabel("Roche filling r_h,m / r_J(pericentre)")
    ax.set_ylabel("mean t = √(σ_T²+⟨v_T⟩²)/σ_R at 1–8 r_h  (<1 radial, >1 tangential)")
    a, b = res.get("original15_slow:rh_rJ_peri", {}), res.get("all_slow:rh_rJ_peri", {})
    ax.set_title(f"slow rotators: ρ = {a.get('rho', np.nan):+.2f} (p = {a.get('p', np.nan):.3f}, N = {a.get('N', 0)}) "
                 f"original → {b.get('rho', np.nan):+.2f} (p = {b.get('p', np.nan):.3f}, N = {b.get('N', 0)}) all",
                 fontsize=9)
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "f_aniso_vs_filling_ext.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
