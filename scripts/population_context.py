"""Population context for the 15-cluster kinematic survey (qualitative; no model fitting).

Usage:  PYTHONPATH=. .venv/Scripts/python scripts/population_context.py

Inputs (all under data/raw/, see docs/POPULATION.md for URLs and download dates):
  baumgardt/combined_table.txt   Baumgardt et al. structural / dynamical parameters (165 GCs)
  baumgardt/orbits_table.txt     Baumgardt et al. orbits (peri / apocentre)
  harris2010/mwgc.dat            Harris (1996, 2010 edition): [Fe/H], E(B-V), ellipticity, cc flag
  deboer2019/tableb1.tsv         de Boer et al. (2019) LIMEPY / SPES fits to Gaia DR2 density profiles
  vasiliev2021/tablea1.tsv       Vasiliev & Baumgardt (2021) Gaia EDR3 member counts
  figures/survey/survey_table.csv  our 15-cluster survey numbers (docs/SURVEY.md)

Outputs:
  figures/population/*.png
  figures/population/population_table.csv     merged table + derived quantities (all GCs)
  figures/population/sample_percentiles.csv   where each survey cluster sits (percentile ranks)
  figures/population/sample_vs_population.csv medians, KS tests (sample vs rest)
  figures/population/correlations.csv         Spearman rank correlations (population + survey)
  figures/population/candidates.csv           Gaia-feasible clusters not in the sample, with gap flags

Derived quantities (assumptions stated, all crude by design):
  age = 12 Gyr for every cluster  ->  N_relax = age / T_rh(Baumgardt).  Age scatter (~1 Gyr) is
      0.04 dex, negligible against the 2.5 dex spread in T_rh.
  r_J(R) = (G M R^2 / (2 V_c^2))^(1/3) for a flat rotation curve, V_c = 220 km/s, evaluated at the
      pericentre and at the apocentre. Roche filling = r_h,m / r_J.  Baumgardt's r_t (Webb et al.
      2013 eq. 8) is also used: r_h,m / r_t.
  rotation: Sollima, Baumgardt & Hilker (2019) amplitude A_Rot divided by Baumgardt's central sigma_0.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
OUT = os.path.join(ROOT, "figures", "population")
os.makedirs(OUT, exist_ok=True)

G_PC = 4.30091e-3          # pc (km/s)^2 / Msun
VC = 220.0                 # km/s, flat Galactic rotation curve (crude)
AGE_YR = 12e9

SURVEY = ["NGC_104", "NGC_6752", "NGC_6121", "NGC_6397", "NGC_5139", "NGC_6656", "NGC_5904",
          "NGC_3201", "NGC_6809", "NGC_288", "NGC_6218", "NGC_6254", "NGC_362", "NGC_7099",
          "NGC_7078"]
SHORT = {"NGC_104": "47Tuc", "NGC_6752": "6752", "NGC_6121": "M4", "NGC_6397": "6397",
         "NGC_5139": "wCen", "NGC_6656": "M22", "NGC_5904": "M5", "NGC_3201": "3201",
         "NGC_6809": "M55", "NGC_288": "288", "NGC_6218": "M12", "NGC_6254": "M10",
         "NGC_362": "362", "NGC_7099": "M30", "NGC_7078": "M15"}
# Qualitative anisotropy class beyond r_h, rotation included (docs/SURVEY.md section 3)
ANISO = {"NGC_3201": "radial", "NGC_6752": "radial", "NGC_7078": "radial", "NGC_6397": "radial",
         "NGC_6121": "tangential", "NGC_6809": "tangential", "NGC_104": "tangential",
         "NGC_5904": "tangential", "NGC_5139": "tangential",
         "NGC_362": "isotropic", "NGC_6656": "isotropic", "NGC_6254": "isotropic",
         "NGC_6218": "isotropic", "NGC_288": "isotropic", "NGC_7099": "isotropic"}
ACOL = {"radial": "#d62728", "tangential": "#1f77b4", "isotropic": "#7f7f7f"}

plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#ececec", "grid.linewidth": 0.6,
                     "axes.edgecolor": "#888888", "legend.frameon": False, "savefig.dpi": 150,
                     "savefig.bbox": "tight"})
POP_C, SAMP_C = "#b9c2cc", "#e8590c"


def key(name):
    return name.replace("_", "").replace(" ", "").lower()


# ---------------------------------------------------------------- readers
def read_baumgardt():
    """Baumgardt's table of structural and dynamical parameters, one row per cluster."""
    cols = ["name", "ra", "dec", "D", "eD", "RGC", "eRGC", "N_RV", "N_PM", "mass", "e_mass", "V",
            "eV", "ML", "eML", "rc", "rh_l", "rh_m", "rt", "lrho_c", "lrho_h", "lsig_c", "lsig_h",
            "lTrh", "lMini", "Tdiss", "M_low", "M_high", "MF", "eMF", "sig0", "vesc", "eta_c",
            "eta_h", "A_rot", "eA_rot", "P_rot"]
    rows = []
    for ln in open(os.path.join(RAW, "baumgardt", "combined_table.txt")):
        if ln.startswith("#") or not ln.strip():
            continue
        t = ln.split()
        rows.append(t + [None] * (len(cols) - len(t)))
    df = pd.DataFrame(rows, columns=cols)
    for c in cols[1:]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def read_orbits():
    """Galactic position and pericentre / apocentre [kpc] of each cluster (Baumgardt)."""
    rows = []
    for ln in open(os.path.join(RAW, "baumgardt", "orbits_table.txt")):
        if ln.startswith("#") or not ln.strip():
            continue
        t = ln.split()
        rows.append(dict(name=t[0], l=float(t[3]), b=float(t[4]), Z=float(t[19]),
                         r_peri=float(t[27]), r_apo=float(t[29])))
    return pd.DataFrame(rows)


def read_harris():
    """Metallicity, reddening, ellipticity and core-collapse flag from Harris (2010), indexed by name key."""
    lines = open(os.path.join(RAW, "harris2010", "mwgc.dat")).read().split("\n")
    p2 = next(i for i, l in enumerate(lines) if "Part II:" in l)
    p3 = next(i for i, l in enumerate(lines) if "Part III:" in l)
    rec = {}

    def num(s):
        """Number in a fixed-width field, or NaN if it is blank."""
        try:
            return float(s)
        except ValueError:
            return np.nan
    for l in lines[p2:p3]:
        if l.startswith(" ") and len(l) > 30 and l[12:18].strip() and l[1:4] != " ID" \
                and num(l[12:18]) == num(l[12:18]):
            rec.setdefault(key(l[:12].strip()), {}).update(
                feh=num(l[12:18]), ebv=num(l[21:28]), ellip=num(l[84:90]) if len(l) > 84 else np.nan)
    for l in lines[p3:]:
        if l.startswith(" ") and len(l) > 55 and key(l[:12].strip()) in rec:
            rec[key(l[:12].strip())]["harris_cc"] = "c" in l[54:58]
    df = pd.DataFrame.from_dict(rec, orient="index")
    df.index.name = "k"
    return df


def read_vizier_tsv(path):
    """Read a tab-separated VizieR table; columns that are mostly numbers become numeric."""
    lines = [l for l in open(path, encoding="utf-8") if not l.startswith("#") and l.strip()]
    hdr = lines[0].rstrip("\n").split("\t")
    data = [l.rstrip("\n").split("\t") for l in lines[3:]]
    df = pd.DataFrame(data, columns=hdr)
    for c in df.columns:
        df[c] = df[c].str.strip()
        conv = pd.to_numeric(df[c], errors="coerce")
        if conv.notna().sum() > 0.5 * len(df):
            df[c] = conv
    return df


# ---------------------------------------------------------------- build table
def build():
    """Merge all catalogues and our survey results into one table and add the derived quantities
    (dynamical age, Roche filling, concentration, relative rotation; see the module description).
    """
    b = read_baumgardt()
    b["k"] = b["name"].map(key)
    o = read_orbits()
    o["k"] = o["name"].map(key)
    h = read_harris()
    db = read_vizier_tsv(os.path.join(RAW, "deboer2019", "tableb1.tsv"))
    db["k"] = db["Name"].map(key)
    db = db[["k", "WKing", "WLime", "gLime", "e_gLime", "rhLime", "rtLime", "etaSPES", "logfPE",
             "e_logfPE", "rtSPES"]]
    vb = read_vizier_tsv(os.path.join(RAW, "vasiliev2021", "tablea1.tsv"))
    vb["k"] = vb["Name"].map(key)
    vb = vb[["k", "Nstar", "Rscale"]].rename(columns={"Nstar": "N_gaia_edr3"})

    df = b.merge(o.drop(columns="name"), on="k", how="left").merge(h, left_on="k", right_index=True,
                                                                     how="left")
    df = df.merge(db, on="k", how="left").merge(vb, on="k", how="left")

    df["in_survey"] = df["name"].isin(SURVEY)
    df["logM"] = np.log10(df["mass"])
    df["c"] = np.log10(df["rt"] / df["rc"])
    df["rc_rh"] = df["rc"] / df["rh_l"]
    df["Trh_Gyr"] = 10 ** df["lTrh"] / 1e9
    df["logNrelax"] = np.log10(AGE_YR) - df["lTrh"]
    df["ecc"] = (df["r_apo"] - df["r_peri"]) / (df["r_apo"] + df["r_peri"])
    for tag, R in (("peri", df["r_peri"]), ("apo", df["r_apo"])):
        rj = (G_PC * df["mass"] * (R * 1e3) ** 2 / (2 * VC ** 2)) ** (1 / 3)
        df[f"rJ_{tag}"] = rj
        df[f"rh_rJ_{tag}"] = df["rh_m"] / rj
    df["rh_rt"] = df["rh_m"] / df["rt"]
    df["Arot_sig0_all"] = df["A_rot"] / df["sig0"]
    # keep only well-measured amplitudes (error < 0.2 sigma_0) for trends
    df["Arot_sig0"] = df["Arot_sig0_all"].where(df["eA_rot"] / df["sig0"] < 0.2)
    df["rot_detected"] = (df["P_rot"] >= 95) & (df["A_rot"] > 2 * df["eA_rot"])
    df["mass_lost_frac"] = 1 - df["mass"] / 10 ** df["lMini"]
    df["sig0_masyr"] = df["sig0"] / (4.74047 * df["D"])   # central 1D sigma in mas/yr
    df["rh_arcmin"] = df["rh_l"] / (df["D"] * 1e3) * 180 / np.pi * 60
    # angular distance from the Galactic centre direction
    lr, br = np.radians(df["l"]), np.radians(df["b"])
    df["ang_GC_deg"] = np.degrees(np.arccos(np.cos(lr) * np.cos(br)))
    df["lrho_c_arcsec"] = df["lrho_c"]  # placeholder kept for clarity of crowding proxy below
    # Gaia-feasibility (qualitative): many members, modest extinction, resolvable, not bulge-crowded
    df["gaia_ok"] = ((df["N_gaia_edr3"] >= 1500) & (df["ebv"].fillna(9) <= 0.45)
                     & (df["rh_arcmin"] >= 0.75) & ~((df["ang_GC_deg"] < 12) & (df["ebv"] > 0.3)))
    df["display"] = [SHORT.get(n, n.replace("_", " ")) for n in df["name"]]

    s = pd.read_csv(os.path.join(ROOT, "figures", "survey", "survey_table.csv"))
    s = s[["name", "tot_1-3", "e_tot_1-3", "ratio_1-3", "e_ratio_1-3", "tot_3-8", "e_tot_3-8",
           "ratio_>8", "tot_>8", "e_tot_>8", "outer_slope", "e_outer_slope", "king_outer_slope",
           "vsig_rh", "e_vsig_rh", "eps", "faint_over_bright", "e_faint_over_bright",
           "ratio_r<0.5"]]
    s = s.rename(columns={c: "sv_" + c for c in s.columns if c != "name"})
    df = df.merge(s, on="name", how="left")
    # t at 1-3 r_h: rotation-inclusive where Gaia reaches it, else (M15) HST about-mean ratio
    df["sv_t13"] = df["sv_tot_1-3"].fillna(df["sv_ratio_1-3"])
    df["sv_et13"] = df["sv_e_tot_1-3"].fillna(df["sv_e_ratio_1-3"])
    df["sv_tmin"] = df[["sv_t13", "sv_tot_3-8"]].min(axis=1)
    df["sv_tmax"] = df[["sv_t13", "sv_tot_3-8"]].max(axis=1)
    df["sv_dslope"] = df["sv_outer_slope"] - df["sv_king_outer_slope"]
    df["aniso_class"] = df["name"].map(ANISO)
    # faint/bright HST sigma ratio implied by Baumgardt's N-body eta (sigma ~ m^eta), using the
    # 47 Tuc tracer masses of PLAN.md (HST faint 0.63, bright 0.78 Msun); crude for other clusters
    df["fb_pred_eta_c"] = (0.63 / 0.78) ** df["eta_c"]
    df["fb_pred_eta_h"] = (0.63 / 0.78) ** df["eta_h"]
    return df


# ---------------------------------------------------------------- plotting helpers
def scatter(ax, df, x, y, logx=False, logy=False, label=True, color_by_aniso=False, pop=True):
    """Scatter plot of column y against x: whole population in grey, survey clusters named on top.

    color_by_aniso colours the survey clusters by anisotropy class; pop=False leaves the others out.
    """
    m = df[x].notna() & df[y].notna()
    p, s = df[m & ~df.in_survey], df[m & df.in_survey]
    if pop:
        ax.scatter(p[x], p[y], s=10, c=POP_C, lw=0, label=f"other GCs ({len(p)})", zorder=1)
    cols = [ACOL[a] for a in s["aniso_class"]] if color_by_aniso else SAMP_C
    ax.scatter(s[x], s[y], s=26, c=cols, edgecolor="k", lw=0.4, zorder=3,
               label=f"survey ({len(s)})" if not color_by_aniso else None)
    if label:
        for _, r in s.iterrows():
            ax.annotate(r["display"], (r[x], r[y]), xytext=(3, 2), textcoords="offset points",
                        fontsize=6.5, color="#333333", zorder=4)
    if logx:
        ax.set_xscale("log")
        lo, hi = ax.get_xlim()
        if hi / lo < 40:   # short axis: label 1, 2, 5 instead of powers of ten only
            ax.xaxis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1, 2, 5)))
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    if logy:
        ax.set_yscale("log")
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def rho(df, x, y):
    """Spearman rank correlation of columns x and y: (coefficient, p-value, number of clusters)."""
    m = df[x].notna() & df[y].notna()
    if m.sum() < 5:
        return np.nan, np.nan, int(m.sum())
    r, p = stats.spearmanr(df.loc[m, x], df.loc[m, y])
    return r, p, int(m.sum())


def annotate_rho(ax, df, x, y):
    """Write the rank correlation of x and y above the panel."""
    r, p, n = rho(df, x, y)
    ax.set_title(f"rank correlation ρ = {r:+.2f} (p = {p:.1g}, N = {n})", fontsize=8, color="#333333")


AX = {"logM": "log₁₀ mass [M☉]", "D": "distance [kpc]", "c": "concentration log₁₀(r_t / r_c)",
      "logNrelax": "dynamical age log₁₀(12 Gyr / T_rh)", "rh_rt": "filling: half-mass / tidal radius r_h,m / r_t",
      "rh_rJ_peri": "filling at pericentre r_h,m / r_J", "r_peri": "pericentre distance [kpc]", "ecc": "orbital eccentricity",
      "MF": "stellar mass-function slope α (Salpeter: −2.3)", "Arot_sig0": "rotation amplitude / central dispersion",
      "ellip": "ellipticity (Harris 2010)", "eta_h": "equipartition index η at r_h (full: −0.5)",
      "eta_c": "equipartition index η in the core", "gLime": "truncation index g (de Boer+ 2019)", "logfPE": "log₁₀ fraction of potential escapers",
      "RGC": "Galactocentric distance [kpc]", "feh": "metallicity [Fe/H]", "lTrh": "log₁₀ half-mass relaxation time [yr]", "rc_rh": "r_c / r_h",
      "mass_lost_frac": "fraction of mass lost, 1 − M / M_initial", "ebv": "reddening E(B−V) [mag]"}


# ---------------------------------------------------------------- figures
def fig_context(df):
    """a_context.png: where the survey clusters lie in the Galactic population."""
    pairs = [("D", "logM", True, False), ("logNrelax", "c", False, False),
             ("logNrelax", "rh_rt", False, False), ("r_peri", "ecc", True, False),
             ("logNrelax", "MF", False, False), ("lTrh", "Arot_sig0", False, False),
             ("RGC", "rh_rJ_peri", True, True), ("logNrelax", "eta_h", False, False),
             ("feh", "ebv", False, True)]
    fig, axs = plt.subplots(3, 3, figsize=(13, 11.5))
    for ax, (x, y, lx, ly) in zip(axs.flat, pairs):
        scatter(ax, df, x, y, lx, ly)
        ax.set_xlabel(AX[x])
        ax.set_ylabel(AX[y])
    axs[0, 0].legend(loc="lower right")
    fig.suptitle("Where the 15 survey clusters (orange) sit in the Milky Way GC population "
                 "(Baumgardt catalogue, 167 GCs; Harris 2010 for [Fe/H], E(B−V))", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "a_context.png"))
    plt.close(fig)


def fig_cdf(df):
    """b_cdf_bias.png: cumulative distributions of the survey and the other clusters, to show which
    parameters our selection favours. Also writes sample_vs_population.csv.
    """
    qs = ["logM", "D", "c", "logNrelax", "rh_rt", "rh_rJ_peri", "r_peri", "ecc", "MF", "eta_h",
          "Arot_sig0", "ebv"]
    fig, axs = plt.subplots(3, 4, figsize=(13, 8.5))
    rows = []
    for ax, q in zip(axs.flat, qs):
        a = df.loc[df.in_survey, q].dropna().sort_values()
        b = df.loc[~df.in_survey, q].dropna().sort_values()
        ax.step(b, np.arange(1, len(b) + 1) / len(b), where="post", c="#555555",
                label=f"other ({len(b)})")
        ax.step(a, np.arange(1, len(a) + 1) / len(a), where="post", c=SAMP_C, lw=1.8,
                label=f"survey ({len(a)})")
        if len(a) >= 3 and len(b) >= 3:
            ks = stats.ks_2samp(a, b)
            ax.set_title(f"KS p = {ks.pvalue:.2g}", fontsize=8)
            rows.append(dict(quantity=q, n_survey=len(a), n_other=len(b),
                             median_survey=a.median(), median_other=b.median(),
                             q10_other=b.quantile(0.1), q90_other=b.quantile(0.9),
                             min_survey=a.min(), max_survey=a.max(), ks_D=ks.statistic,
                             ks_p=ks.pvalue))
        ax.set_xlabel(AX.get(q, q))
        if ax in axs[:, 0]:
            ax.set_ylabel("fraction of clusters below")
        if q in ("D", "r_peri", "rh_rJ_peri", "rh_rt"):
            ax.set_xscale("log")
            ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_ylim(0, 1.02)
    axs[0, 0].legend(loc="lower right")
    fig.suptitle("Which clusters does the survey favour? Cumulative distributions, survey against all other clusters "
                 "(KS p: probability of so large a difference by chance)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "b_cdf_bias.png"))
    plt.close(fig)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "sample_vs_population.csv"), index=False,
                              float_format="%.4g")


def fig_trends(df):
    """c_trends.png: correlations in the whole population that matter for the choice of models."""
    panels = [("logM", "Arot_sig0", False), ("logNrelax", "Arot_sig0", False),
              ("ellip", "Arot_sig0", False), ("logNrelax", "eta_h", False),
              ("logNrelax", "MF", False), ("logNrelax", "rh_rt", False),
              ("rh_rt", "gLime", False), ("r_peri", "logfPE", True), ("rh_rJ_peri", "gLime", True)]
    fig, axs = plt.subplots(3, 3, figsize=(13, 11.5))
    for ax, (x, y, lx) in zip(axs.flat, panels):
        scatter(ax, df, x, y, logx=lx)
        if y == "Arot_sig0":
            m = df["P_rot"].notna() & ~df["rot_detected"]
            ax.scatter(df.loc[m, x], df.loc[m, y], s=26, facecolor="none", edgecolor="#555555",
                       lw=0.6, zorder=2, label="no significant rotation")
        ax.set_xlabel(AX[x])
        ax.set_ylabel(AX[y])
        annotate_rho(ax, df, x, y)
    axs[0, 0].legend(loc="upper left", frameon=True, fontsize=7)
    fig.suptitle("Trends in the whole population that matter for the models (grey: all clusters with data; orange: survey)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "c_trends.png"))
    plt.close(fig)


def fig_survey_vs_params(df):
    """d_survey_vs_params.png: anisotropy and outer slope of the survey clusters against their parameters."""
    s = df[df.in_survey]
    xs = [("logNrelax", False), ("rh_rt", False), ("r_peri", True), ("c", False), ("logM", False),
          ("Arot_sig0", False)]
    ys = [("sv_tmin", "smallest t at 1–8 r_h"), ("sv_tmax", "largest t at 1–8 r_h"),
          ("sv_dslope", "outer dispersion slope − King slope")]
    fig, axs = plt.subplots(len(ys), len(xs), figsize=(16, 8.5), sharey="row")
    for i, (y, ylab) in enumerate(ys):
        for j, (x, lx) in enumerate(xs):
            ax = axs[i, j]
            scatter(ax, s, x, y, logx=lx, color_by_aniso=True, pop=False, label=(i == 0))
            if y.startswith("sv_t"):
                ax.axhline(1, c="k", lw=0.6)
            r, p, n = rho(s, x, y)
            ax.set_title(f"ρ={r:+.2f}, p={p:.2f}, N={n}", fontsize=7.5)
            if i == len(ys) - 1:
                ax.set_xlabel(AX[x])
            if j == 0:
                ax.set_ylabel(ylab)
    for a, ccol in ACOL.items():
        axs[0, 0].scatter([], [], c=ccol, edgecolor="k", lw=0.4, label=a)
    axs[0, 0].legend(loc="lower left", fontsize=7)
    fig.suptitle("Survey findings against cluster parameters (15 clusters: hints only). "
                 "t = √(σ_T²+⟨v_T⟩²)/σ_R: < 1 radial, > 1 tangential. Colour: anisotropy class beyond r_h",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "d_survey_vs_params.png"))
    plt.close(fig)


def fig_filling(df):
    """Anisotropy (rotation-inclusive t) vs Roche filling at pericentre, slow vs fast rotators."""
    s = df[df.in_survey].copy()
    fast = s["sv_vsig_rh"] >= 0.3
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.4), sharey=True)
    for ax, x, lx in zip(axs, ["rh_rJ_peri", "rh_rt", "logNrelax"], [True, True, False]):
        for col, ecol, lab, dx in (("sv_t13", "sv_et13", "1–3 r_h", 0.985),
                                   ("sv_tot_3-8", "sv_e_tot_3-8", "3–8 r_h", 1.015)):
            xx = s[x] * dx if lx else s[x] + (dx - 1) * 2
            for fl, mk in ((~fast, "o"), (fast, "s")):
                ax.errorbar(xx[fl], s.loc[fl, col], yerr=s.loc[fl, ecol], fmt=mk, ms=5,
                            mfc=("#1f77b4" if col == "sv_t13" else "#ff7f0e") if mk == "o" else "none",
                            mec="#1f77b4" if col == "sv_t13" else "#ff7f0e", ecolor="#bbbbbb",
                            lw=0.8, label=f"{lab}, {'v/σ<0.3' if mk == 'o' else 'v/σ≥0.3 (rotator)'}")
        for _, r in s.iterrows():
            ax.annotate(r["display"], (r[x], r["sv_t13"]), xytext=(3, 3), textcoords="offset points",
                        fontsize=6.5)
        ax.axhline(1, c="k", lw=0.6)
        if lx:
            ax.set_xscale("log")
            ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xlabel(AX[x])
        sl = s[~fast]
        r1, p1, n1 = rho(sl.assign(tm=sl[["sv_t13", "sv_tot_3-8"]].mean(axis=1)), x, "tm")
        ax.set_title(f"slow rotators: ρ(x, mean t) = {r1:+.2f}, p = {p1:.2f}, N = {n1}", fontsize=8)
    axs[0].set_ylabel("t = √(σ_T²+⟨v_T⟩²)/σ_R  (<1 radial, >1 tangential)")
    axs[0].legend(fontsize=6.5, loc="upper left")
    fig.suptitle("Hint (15 clusters): among slow rotators, radial bias in Roche-underfilling clusters, "
                 "tangential in filling ones (r_J at pericentre, flat V_c = 220 km/s)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "f_aniso_vs_filling.png"))
    plt.close(fig)


def correlations(df):
    """Rank correlations in the population and in the survey, written to correlations.csv."""
    rows = []
    pop_pairs = [("logM", "Arot_sig0"), ("lTrh", "Arot_sig0"), ("logNrelax", "Arot_sig0"),
                 ("ellip", "Arot_sig0"), ("logM", "ellip"), ("logNrelax", "ellip"),
                 ("logNrelax", "eta_h"), ("logNrelax", "eta_c"), ("logNrelax", "MF"),
                 ("mass_lost_frac", "MF"), ("logNrelax", "rh_rt"), ("logNrelax", "rh_rJ_peri"),
                 ("logNrelax", "c"), ("rh_rt", "gLime"), ("rh_rJ_peri", "gLime"),
                 ("r_peri", "logfPE"), ("rh_rt", "logfPE"), ("c", "logfPE"), ("logM", "logfPE"),
                 ("logNrelax", "gLime"), ("rh_rt", "MF")]
    for x, y in pop_pairs:
        for scope, d in (("population", df), ("rotation-detected", df[df["rot_detected"]])):
            if y != "Arot_sig0" and scope != "population":
                continue
            r, p, n = rho(d, x, y)
            rows.append(dict(scope=scope, x=x, y=y, spearman_rho=r, p=p, N=n))
    s = df[df.in_survey].copy()
    s["sv_tmean"] = s[["sv_t13", "sv_tot_3-8"]].mean(axis=1)
    for x in ["rh_rJ_peri", "rh_rJ_apo", "rh_rt", "logNrelax", "gLime", "c", "r_peri"]:
        r, p, n = rho(s[s["sv_vsig_rh"] < 0.3], x, "sv_tmean")
        rows.append(dict(scope="survey15_slow_rotators", x=x, y="sv_tmean", spearman_rho=r, p=p, N=n))
    for x in ["logNrelax", "rh_rt", "rh_rJ_peri", "r_peri", "ecc", "c", "logM", "Arot_sig0", "MF",
              "eta_h", "gLime", "logfPE"]:
        for y in ["sv_t13", "sv_tot_3-8", "sv_tmin", "sv_tmax", "sv_outer_slope", "sv_dslope",
                  "sv_faint_over_bright", "sv_vsig_rh", "sv_eps", "sv_ratio_r<0.5"]:
            r, p, n = rho(s, x, y)
            rows.append(dict(scope="survey15", x=x, y=y, spearman_rho=r, p=p, N=n))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "correlations.csv"), index=False, float_format="%.3g")
    return out


def percentiles(df):
    """Percentile of each survey cluster within the population, written to sample_percentiles.csv."""
    qs = ["logM", "D", "c", "rc_rh", "logNrelax", "rh_rt", "rh_rJ_peri", "r_peri", "ecc", "MF",
          "eta_h", "Arot_sig0", "ellip", "gLime", "logfPE", "ebv", "N_gaia_edr3"]
    rows = []
    for _, r in df[df.in_survey].iterrows():
        d = dict(name=r["name"], display=r["display"], aniso_class=r["aniso_class"])
        for q in qs:
            pop = df[q].dropna()
            d[q] = r[q]
            d["pct_" + q] = stats.percentileofscore(pop, r[q]) if pd.notna(r[q]) else np.nan
        rows.append(d)
    out = pd.DataFrame(rows).sort_values("logNrelax")
    out.to_csv(os.path.join(OUT, "sample_percentiles.csv"), index=False, float_format="%.4g")
    return out


def candidates(df):
    """Clusters that Gaia can measure but that are not in the survey, flagged by the gaps they would fill.

    Written to candidates.csv; a second table compares the survey with all Gaia-feasible clusters, to
    see how much of the selection bias is unavoidable.
    """
    s = df[df.in_survey]
    c = df[~df.in_survey & df["gaia_ok"]].copy()
    # gap flags relative to the survey range
    c["gap_young"] = c["logNrelax"] < s["logNrelax"].min() + 0.15
    c["gap_filling"] = c["rh_rt"] > s["rh_rt"].quantile(0.85)
    c["gap_underfill"] = c["rh_rt"] < s["rh_rt"].min()
    c["gap_small_peri"] = c["r_peri"] < s["r_peri"].quantile(0.15)
    c["gap_depleted_MF"] = c["MF"] > s["MF"].max() - 0.1
    c["gap_rotator"] = c["rot_detected"] & (c["Arot_sig0"] > 0.15)
    c["gap_low_mass"] = c["logM"] < s["logM"].min()
    c["gap_far_outer"] = c["RGC"] > 15
    flags = [k for k in c.columns if k.startswith("gap_")]
    c["n_gaps"] = c[flags].sum(axis=1)
    keep = ["name", "display", "D", "RGC", "logM", "c", "rc_rh", "logNrelax", "rh_rt", "rh_rJ_peri",
            "r_peri", "ecc", "MF", "eta_h", "A_rot", "Arot_sig0", "P_rot", "ellip", "ebv", "b",
            "rh_arcmin", "N_gaia_edr3", "sig0_masyr", "gLime", "logfPE"] + flags + ["n_gaps"]
    c = c[keep].sort_values(["n_gaps", "N_gaia_edr3"], ascending=False)
    c.to_csv(os.path.join(OUT, "candidates.csv"), index=False, float_format="%.4g")
    # survey vs the Gaia-feasible rest: how much of the bias is imposed by Gaia feasibility?
    rows = []
    for q in ["logM", "D", "c", "logNrelax", "rh_rt", "rh_rJ_peri", "r_peri", "ecc", "MF"]:
        a, b = s[q].dropna(), df.loc[~df.in_survey & df["gaia_ok"], q].dropna()
        rows.append(dict(quantity=q, n_survey=len(a), n_gaia_feasible_other=len(b),
                         median_survey=a.median(), median_other=b.median(), min_other=b.min(),
                         max_other=b.max(), ks_p=stats.ks_2samp(a, b).pvalue))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "sample_vs_gaia_feasible.csv"), index=False,
                              float_format="%.4g")
    return c


# chosen by hand from candidates.csv (reasons in docs/POPULATION.md section 6)
RECOMMENDED = ["NGC_5272", "NGC_6205", "NGC_4372", "NGC_6171", "NGC_6362", "NGC_6838", "NGC_2808",
               "NGC_7089", "NGC_6341", "NGC_6352", "NGC_6144", "NGC_4590", "NGC_6723"]


def fig_candidates(df):
    """e_candidates.png: the recommended additions and the gaps they fill."""
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
    rec = df[df["name"].isin(RECOMMENDED)]
    ok = df[~df.in_survey & df["gaia_ok"] & ~df["name"].isin(RECOMMENDED)]
    for ax, (x, y, lx) in zip(axs, [("logNrelax", "rh_rJ_peri", False), ("r_peri", "MF", True),
                                    ("logM", "Arot_sig0", False)]):
        scatter(ax, df, x, y, logx=lx, label=False)
        ax.scatter(ok[x], ok[y], s=18, facecolor="none", edgecolor="#2b8a3e", lw=0.7, zorder=2,
                   label="other Gaia-feasible")
        ax.scatter(rec[x], rec[y], s=40, marker="*", c="#2b8a3e", zorder=5, label="recommended")
        for _, r in rec.iterrows():
            if pd.notna(r[x]) and pd.notna(r[y]):
                ax.annotate(r["display"].replace("NGC ", ""), (r[x], r[y]), xytext=(3, -8),
                            textcoords="offset points", fontsize=6.5, color="#2b8a3e")
        for _, r in df[df.in_survey].iterrows():
            if pd.notna(r[x]) and pd.notna(r[y]):
                ax.annotate(r["display"], (r[x], r[y]), xytext=(3, 2), textcoords="offset points",
                            fontsize=6, color="#a33")
        ax.set_xlabel(AX[x])
        ax.set_ylabel(AX[y])
    axs[0].legend(loc="upper left", fontsize=7)
    fig.suptitle("Filling the gaps: recommended additions (green stars) among Gaia-feasible GCs "
                 "(≥1500 EDR3 members, E(B−V) ≤ 0.45, r_h ≥ 0.75′, not bulge-crowded)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "e_candidates.png"))
    plt.close(fig)


def main():
    """Build the table, draw all figures, write all tables and print the main numbers."""
    df = build()
    df.to_csv(os.path.join(OUT, "population_table.csv"), index=False, float_format="%.5g")
    fig_context(df)
    fig_cdf(df)
    fig_trends(df)
    fig_survey_vs_params(df)
    fig_filling(df)
    cor = correlations(df)
    pct = percentiles(df)
    cand = candidates(df)
    fig_candidates(df)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200)
    print("N clusters:", len(df), " with orbits:", df.r_peri.notna().sum(), " Harris match:",
          df.feh.notna().sum(), " deBoer:", df.gLime.notna().sum(), " VB21:",
          df.N_gaia_edr3.notna().sum(), " rot measured:", df.P_rot.notna().sum(),
          " rot detected:", df.rot_detected.sum())
    print(pd.read_csv(os.path.join(OUT, "sample_vs_population.csv")).to_string())
    print(pct[["display", "aniso_class", "logM", "pct_logM", "logNrelax", "pct_logNrelax", "rh_rt",
               "pct_rh_rt", "r_peri", "ecc", "MF", "pct_MF", "eta_h", "Arot_sig0", "gLime",
               "logfPE"]].to_string())
    print(cor[cor.scope != "survey15"].to_string())
    sc = cor[(cor.scope.str.startswith("survey15")) & ((cor.p < 0.1) | (cor.scope != "survey15"))]
    print("survey correlations with p<0.1:\n", sc.to_string())
    print(cand.head(45).to_string())
    print(df[df.in_survey][["display", "eta_c", "eta_h", "fb_pred_eta_c", "fb_pred_eta_h",
                            "sv_faint_over_bright", "sv_e_faint_over_bright"]].to_string())
    print(df[df["name"].isin(RECOMMENDED)][["display", "D", "logM", "c", "logNrelax", "rh_rt",
                                            "r_peri", "ecc", "MF", "Arot_sig0", "P_rot", "ellip",
                                            "ebv", "N_gaia_edr3", "gaia_ok"]].to_string())


if __name__ == "__main__":
    main()
