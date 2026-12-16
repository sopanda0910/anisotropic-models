"""Phase D.2: Gaia DR4 quality cuts, cluster frame, perspective correction and
PM-space membership (XD mixture) for one cluster.

Usage:  .venv/Scripts/python scripts/prepare_gaia.py NGC6752 [--glim 19] [--floor 0.01]

Outputs (data/interim/):
  <name>_gaia.csv.gz          all sources with a main-pipeline astrometric solution, with
                              cluster-frame coordinates, perspective-corrected PMs,
                              quality flags, membership probability p_mem and the
                              per-star log field likelihood logLf (for later mixture fits)
  <name>_gaia_cuts.csv        the sequence of cuts and how many sources each removes
  <name>_gaia_xd.npz          fitted mixture model parameters
See docs/DATA.md for the description of every step.
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import gcdata as g  # noqa: E402

USECOLS = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec",
           "pmdec_error", "pmra_pmdec_corr", "astrometry_origin", "ruwe", "astrometric_excess_noise",
           "visibility_periods_used", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude",
           "unreliable_astrometry", "blended", "tentative_parallax_bias", "phot_g_mean_mag",
           "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp", "radial_velocity", "radial_velocity_error",
           "rv_nb_transits", "rv_renormalised_gof", "rv_single_outlier_probability", "has_systemic_rv",
           "rv_assumed_sb2", "radial_velocity_origin", "grvs_mag", "rvs_spec_sig_to_noise",
           "phot_variable_flag"]

# PM of the SMC (Gaia Collaboration, Luri et al. 2021) used only to initialise a field component
SMC_PM = (0.686, -1.237)


def load(p):
    """Read the raw Gaia DR4 table of cluster p, only the columns needed, with compact number types."""
    f = os.path.join(g.RAW, "gaia_dr4", f"{p['gaia_name']}_gaia_source.csv.gz")
    dt = {c: "float32" for c in ["parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ruwe",
                                  "astrometric_excess_noise", "ipd_gof_harmonic_amplitude",
                                  "tentative_parallax_bias", "phot_g_mean_mag", "phot_bp_mean_mag",
                                  "phot_rp_mean_mag", "bp_rp", "radial_velocity_error",
                                  "rv_renormalised_gof", "rv_single_outlier_probability", "grvs_mag",
                                  "rvs_spec_sig_to_noise"]}
    t0 = time.time()
    df = pd.read_csv(f, usecols=USECOLS, dtype=dt)
    print(f"[{p['name']}] read {len(df)} rows in {time.time() - t0:.0f}s", flush=True)
    return df


def quality_cuts(df, glim, plx_nsig, plx_floor, p):
    """Sequential cuts; returns boolean mask of the kinematic sample and a cut table."""
    D = p["D"]
    plx_cl = 1.0 / D
    df["plx_corr"] = df["parallax"] - df["tentative_parallax_bias"].fillna(0.0)
    cuts = [
        ("main astrometric solution (astrometry_origin == all_source_astrometry)",
         df["astrometry_origin"] == "all_source_astrometry"),
        ("unreliable_astrometry == False", df["unreliable_astrometry"] == False),  # noqa: E712
        ("ruwe < 1.3", df["ruwe"] < 1.3),
        ("ipd_frac_multi_peak <= 2", df["ipd_frac_multi_peak"] <= 2),
        ("visibility_periods_used >= 10", df["visibility_periods_used"] >= 10),
        ("astrometric_excess_noise < 0.5 mas", df["astrometric_excess_noise"] < 0.5),
        ("blended == 0", df["blended"] == 0),
        (f"G < {glim}", df["phot_g_mean_mag"] < glim),
        (f"|plx_corr - 1/D| < {plx_nsig} sqrt(e_plx^2 + {plx_floor}^2)",
         np.abs(df["plx_corr"] - plx_cl) < plx_nsig * np.hypot(df["parallax_error"], plx_floor)),
    ]
    mask = np.ones(len(df), bool)
    rows = [("all sources with a PM in the cone", len(df), 0)]
    flags = {}
    for i, (name, c) in enumerate(cuts):
        c = c.fillna(False).values if hasattr(c, "fillna") else np.asarray(c)
        new = mask & c
        rows.append((name, int(new.sum()), int(mask.sum() - new.sum())))
        flags[f"q{i + 1}"] = c
        mask = new
    tab = pd.DataFrame(rows, columns=["cut", "n_remaining", "n_removed"])
    # flag columns: pass_astrom = cuts 1-7 (astrometric quality), pass_kin = all
    df["pass_astrom"] = np.all([flags[f"q{i}"] for i in range(1, 8)], axis=0)
    df["pass_plx"] = flags["q9"]
    df["pass_kin"] = mask
    return mask, tab


def bins_and_cells(df, redges, nsec):
    """(ring, cell) index of every star: rings in radius, each divided into nsec position-angle sectors.

    The cluster dispersion is constant in a ring; the mixture fractions are free in each cell.
    """
    rb = np.clip(np.searchsorted(redges, df["R"].values) - 1, 0, len(redges) - 2)
    sec = np.clip((df["PA"].values / (360.0 / nsec)).astype(int), 0, nsec - 1)
    return rb, rb * nsec + sec


def field_init(name, u):
    """Initial field components (mean, cov) in the relative-PM frame."""
    far = np.hypot(u[:, 0], u[:, 1]) > 2.0
    med = np.median(u[far], axis=0) if far.sum() > 100 else np.array([0.0, 0.0])
    comps = [(med, np.diag([4.0, 4.0]) ** 2 / 4), (med + [1, -1], np.diag([2.0, 2.0])),
             (med - [1, -1], np.diag([10.0, 10.0]))]
    return comps


def run(name, glim=19.0, floor=0.01, err_scale=1.0, plx_nsig=3.0, plx_floor=0.02):
    """From the raw Gaia table to the membership catalogue of one cluster.

    1. Quality cuts (magnitude limit glim, parallax within plx_nsig errors plus plx_floor [mas]).
    2. Up to three passes of the membership model (one cluster Gaussian per ring + field Gaussians,
       deconvolved from the errors), each time re-centring on the fitted systemic proper motion.
    3. Membership probability for every star with a standard solution, a parallax check, and output to
       data/interim/<cluster>_gaia*.
    err_scale multiplies the catalogue errors; floor [mas/yr] is added to them in quadrature.
    """
    p = g.cluster_params(name)
    out_base = os.path.join(g.INTERIM, p["gaia_name"])
    df = load(p)
    mask, tab = quality_cuts(df, glim, plx_nsig, plx_floor, p)
    print(tab.to_string(index=False))

    # radial bins for the membership model (cluster dispersion per bin) and PA sectors
    redges = np.array([0, 0.5, 1, 1.5, 2.2, 3.3, 5, 7.5, 11, 17, 25, 37, 55, 80, 120, 200.0])
    nsec = 8
    pm0 = [p["pmra0"], p["pmdec0"]]
    fit = None
    for it in range(3):
        g.add_cluster_frame(df, p, pmra0=pm0[0], pmdec0=pm0[1])
        rb, cell = bins_and_cells(df, redges, nsec)
        df["rbin"], df["cell"] = rb, cell
        S = np.c_[df["cxx"] * err_scale ** 2 + floor ** 2, df["cxy"] * err_scale ** 2,
                  df["cyy"] * err_scale ** 2 + floor ** 2]
        u = df[["mux", "muy"]].values
        k = mask
        if fit is None:
            fi = field_init(name, u[k])
            if p["name"] in ("NGC_104", "NGC_362"):
                # SMC (background of 47 Tuc and NGC 362): its PM in the cluster's relative
                # frame (approximate; refined by EM)
                fi += [(np.array([SMC_PM[0] - pm0[0], SMC_PM[1] - pm0[1]]), np.diag([0.3, 0.3]) ** 2),
                       (np.array([SMC_PM[0] - pm0[0], SMC_PM[1] - pm0[1]]), np.diag([0.8, 0.8]) ** 2)]
        else:
            fi = [(fit["m"][j], fit["T"][j]) for j in range(1, len(fit["m"]))]
        print(f"[{name}] XD pass {it + 1}: {k.sum()} stars, systemic PM = {pm0}", flush=True)
        fit = g.xd_membership(u[k], S[k], rb[k], cell[k], len(redges) - 1, (len(redges) - 1) * nsec,
                              fi, sig_init=0.3, n_iter=400, verbose=True)
        dm = fit["m"][0]
        print(f"   cluster mean offset (mux, muy) = {dm}", flush=True)
        if np.hypot(*dm) < 0.002:
            break
        # at the centre (mux, muy) = (pmra*, pmdec); update the systemic PM
        pm0 = [pm0[0] + dm[0], pm0[1] + dm[1]]
        fit = dict(fit)
    # final probabilities for every source with a main-pipeline solution
    good = df["astrometry_origin"].eq("all_source_astrometry").values & np.isfinite(u).all(1)
    q, logL, logLf = g.xd_component_loglik(u[good], S[good], rb[good], cell[good], fit)
    df["p_mem"] = np.nan
    df["logLf"] = np.nan
    df["logLc"] = np.nan
    df.loc[good, "p_mem"] = q[:, 0]
    df.loc[good, "logLf"] = logLf
    df.loc[good, "logLc"] = logL[:, 0]
    df["p_mem_kin"] = np.where(df["pass_kin"], df["p_mem"], np.nan)

    # parallax check on secure members (bright, good astrometry)
    sec = df["pass_astrom"] & (df["p_mem"] > 0.9) & (df["phot_g_mean_mag"] < 17)
    w = 1 / df.loc[sec, "parallax_error"] ** 2
    plx_raw = np.sum(w * df.loc[sec, "parallax"]) / w.sum()
    plx_cor = np.sum(w * df.loc[sec, "plx_corr"]) / w.sum()
    summary = dict(
        name=name, n_input=len(df), n_kin=int(mask.sum()),
        n_mem_p05=int((df["p_mem_kin"] > 0.5).sum()), n_mem_p09=int((df["p_mem_kin"] > 0.9).sum()),
        sum_p=float(np.nansum(df["p_mem_kin"])),
        pmra0_fit=pm0[0] + fit["m"][0][0], pmdec0_fit=pm0[1] + fit["m"][0][1],
        pmra0_bm=p["pmra0"], pmdec0_bm=p["pmdec0"],
        plx_members_raw=float(plx_raw), plx_members_corr=float(plx_cor), plx_expected=1 / p["D"],
        n_plx_members=int(sec.sum()),
        sig_bins_masyr=np.sqrt(fit["s2"]).round(4).tolist(), redges=redges.tolist(),
        field_means=fit["m"][1:].round(3).tolist(),
        field_sig=[np.sqrt(np.diag(T)).round(3).tolist() for T in fit["T"][1:]],
        glim=glim, floor=floor, err_scale=err_scale,
    )
    print(json.dumps(summary, indent=1))
    np.savez(out_base + "_gaia_xd.npz", m=fit["m"], T=fit["T"], s2=fit["s2"], w=fit["w"],
             redges=redges, nsec=nsec, pm0=np.array(pm0), floor=floor, err_scale=err_scale)
    tab.to_csv(out_base + "_gaia_cuts.csv", index=False)
    with open(out_base + "_gaia_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    keep = good & ((df["p_mem"] > 0.001).values | df["pass_kin"].values | df["radial_velocity"].notna().values)
    cols = ["source_id", "ra", "dec", "x", "y", "R", "R_pc", "PA", "parallax", "parallax_error", "plx_corr",
            "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "mux", "muy", "muR", "muT",
            "cxx", "cxy", "cyy", "cRR", "cRT", "cTT", "ruwe", "astrometric_excess_noise",
            "ipd_frac_multi_peak", "visibility_periods_used", "phot_g_mean_mag", "bp_rp",
            "radial_velocity", "radial_velocity_error", "rv_nb_transits", "rv_renormalised_gof",
            "rv_single_outlier_probability", "has_systemic_rv", "rv_assumed_sb2", "radial_velocity_origin",
            "grvs_mag", "rvs_spec_sig_to_noise", "phot_variable_flag", "rv_persp", "pass_astrom", "pass_plx",
            "pass_kin", "rbin", "cell", "p_mem", "p_mem_kin", "logLf", "logLc"]
    g.save_csv(df.loc[keep, cols], out_base + "_gaia.csv.gz", compression="gzip")
    # also a light field sample for VPD/sky plots (random 20% of the non-members passing cuts)
    nonmem = df.loc[mask & (df["p_mem"] <= 0.001).values]
    fld = nonmem.sample(n=min(len(nonmem), 60000), random_state=1)
    g.save_csv(fld[["ra", "dec", "x", "y", "R", "mux", "muy", "phot_g_mean_mag", "bp_rp", "p_mem"]],
               out_base + "_gaia_fieldsample.csv.gz", compression="gzip")
    print(f"[{name}] wrote {keep.sum()} rows to {out_base}_gaia.csv.gz")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--glim", type=float, default=19.0)
    ap.add_argument("--floor", type=float, default=0.01)
    ap.add_argument("--err-scale", type=float, default=1.0)
    a = ap.parse_args()
    run(a.name, a.glim, a.floor, a.err_scale)
