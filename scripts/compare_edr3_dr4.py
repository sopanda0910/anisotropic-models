"""47 Tuc: is the DR4 sigma_R excess at R ~ 3.5-8' real or a DR4 systematic?

Compares Gaia DR3 (= EDR3 astrometry, epoch J2016.0) and DR4 (J2017.5) proper motions for
the *same* stars (docs/DATA.md section 15).

Usage:  .venv/Scripts/python scripts/compare_edr3_dr4.py [--nboot 40]

Inputs
  data/interim/NGC104_gaia.csv.gz              DR4 catalogue with frame + membership (prepare_gaia.py)
  data/interim/NGC104_gaia_xd.npz              DR4 XD membership model (field components)
  data/interim/NGC104_prof_gaia.csv            DR4 profile (annuli are reused)
  data/raw/gaia_dr3/NGC104_gaia_dr3.csv.gz     DR3 gaia_source cone (fetch_gaia_dr3.py)
  data/raw/gaia_dr3/NGC104_dr3_neighbourhood.csv.gz   official DR4<->DR3 association
  data/raw/gaia_dr4/NGC104_gaia_source.csv.gz  (for the local source density)
  data/raw/baumgardt/rv.dat                    VB21 (EDR3) 1D PM dispersion profile

Steps
  1. Match: gaiadr4.dr3_neighbourhood, probable_match == True, unique in both directions.
     Cross-check: nearest DR3 neighbour within 0.1" after propagating DR3 to J2017.5.
  2. Sample: DR4 pass_kin (same cuts and XD membership as the DR4 profile) AND DR3
     ruwe < 1.4, ipd_frac_multi_peak <= 2, visibility_periods_used >= 10,
     astrometric_excess_noise < 0.5 mas.  Variant "strict": additionally DR3 ruwe < 1.15 and
     ipd_gof_harmonic_amplitude < exp(0.18 (G - 33)) (VB21-like).
  3. Both releases are put in the same cluster frame (DR4 positions for R and PA, each
     release's own systemic PM, exact perspective correction; gcdata.add_cluster_frame).
     DR3's field likelihood is re-evaluated with the DR4 XD field model and DR3 errors.
  4. ML error-deconvolved (sigma_R, sigma_T) per annulus with gcdata.fit_pm_bin (mixture with
     the fixed field likelihood, as in explore_kinematics.pm_profile), for DR3 and DR4.
     Paired bootstrap (resampling stars) for the DR4-DR3 differences.
  5. Per-star differences Delta mu = DR4 - DR3 for secure members (p_mem > 0.9): robust
     scatter and mean vs R, G and local density; normalised scatter
     Delta / sqrt(e3^2 + e4^2) (error-scale test).

Outputs
  data/interim/NGC104_edr3_dr4_prof.csv, NGC104_edr3_dr4_diff_{R,G,dens}.csv,
  NGC104_edr3_dr4_summary.json, figures/data/NGC104/edr3_vs_dr4_{profiles,diffs}.png
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import gcdata as g  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402

C = dict(dr4="#257de0", dr3="#f47230", ref="#666666", full="#9dc8f7")
RMAX = 16.5             # arcmin, DR3 cone radius
DT = 1.5                # yr, J2016.0 -> J2017.5
MAD = 1.4826


def rstd(x):
    x = np.asarray(x)
    return MAD * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def load(p):
    """Read the 47 Tuc inputs: DR4 kinematic sample inside RMAX, its membership model, the DR3 sources,
    and the Gaia DR3-DR4 neighbourhood table.
    """
    G = pd.read_csv(os.path.join(g.INTERIM, "NGC104_gaia.csv.gz"))
    G = G[G.pass_kin & (G.R < RMAX)].copy()
    xd = np.load(os.path.join(g.INTERIM, "NGC104_gaia_xd.npz"), allow_pickle=True)
    D3 = pd.read_csv(os.path.join(g.RAW, "gaia_dr3", "NGC104_gaia_dr3.csv.gz"))
    NB = pd.read_csv(os.path.join(g.RAW, "gaia_dr3", "NGC104_dr3_neighbourhood.csv.gz"))
    return G, xd, D3, NB


def match(G, D3, NB, p, summ):
    """Pair each DR4 star with its DR3 source.

    Uses the official neighbourhood table, keeping only probable and one-to-one matches. A purely
    positional match (0.1 arcsec, DR3 moved to the DR4 epoch) is done as a cross-check; its agreement
    and all counts are written into `summ`. DR3 columns get the suffix "_3".
    """
    nb = NB[NB.probable_match & NB.source_id.isin(G.source_id) & NB.dr3_source_id.isin(D3.source_id)]
    nb = nb[~nb.source_id.duplicated(keep=False) & ~nb.dr3_source_id.duplicated(keep=False)]
    summ["n_dr4_kin_R<16.5"] = len(G)
    summ["n_dr4_kin_same_source_id_in_dr3"] = int(np.isin(G.source_id, D3.source_id).sum())
    summ["n_neighbourhood_unique_probable_match"] = len(nb)
    summ["n_neighbourhood_match_same_id"] = int((nb.source_id == nb.dr3_source_id).sum())
    # positional cross-check: DR3 propagated to J2017.5 (small-angle, fine at 1.5 yr)
    ra3 = D3.ra + D3.pmra * DT / 3.6e6 / np.cos(np.deg2rad(D3.dec))
    de3 = D3.dec + D3.pmdec * DT / 3.6e6
    idx, sep = g.crossmatch(G.ra.values, G.dec.values, ra3.values, de3.values, 0.1, p["ra0"], p["dec0"])
    pos = pd.DataFrame(dict(source_id=G.source_id.values, dr3_pos=np.where(idx >= 0, D3.source_id.values[np.clip(idx, 0, None)], -1),
                            sep=sep))
    pos = pos[pos.dr3_pos >= 0]
    pos = pos[~pos.dr3_pos.duplicated(keep=False)]
    chk = nb.merge(pos, on="source_id", how="outer")
    summ["n_positional_match_0.1as_unique"] = len(pos)
    summ["n_positional_agrees_with_neighbourhood"] = int((chk.dr3_source_id == chk.dr3_pos).sum())
    summ["median_sep_positional_mas"] = float(np.median(pos.sep) * 1e3)
    d3 = D3.add_suffix("_3").rename(columns={"source_id_3": "dr3_source_id"})
    M = G.merge(nb[["source_id", "dr3_source_id", "angular_distance", "magnitude_difference"]], on="source_id")
    M = M.merge(d3, on="dr3_source_id")
    return M


def dr3_quality(M):
    """(base, strict) boolean masks of good DR3 astrometry.

    base   close to the cuts of our DR4 sample (RUWE < 1.4 etc.);
    strict adds the tighter RUWE and scan-angle amplitude cuts in the style of Vasiliev & Baumgardt 2021.
    """
    base = ((M.ruwe_3 < 1.4) & (M.ipd_frac_multi_peak_3 <= 2) & (M.visibility_periods_used_3 >= 10)
            & (M.astrometric_excess_noise_3 < 0.5) & M.pmra_3.notna())
    strict = base & (M.ruwe_3 < 1.15) & (M.ipd_gof_harmonic_amplitude_3 < np.exp(0.18 * (M.phot_g_mean_mag_3 - 33)))
    return base.values, strict.values


def frames(M, p, xd):
    """Recompute both releases in the same frame. DR4 with the XD systemic PM (reproduces the
    catalogue); DR3 with its own systemic PM (DR4 + median member offset)."""
    pm0 = xd["pm0"]
    floor = float(xd["floor"])
    d4 = pd.DataFrame(dict(ra=M.ra, dec=M.dec, pmra=M.pmra, pmdec=M.pmdec, pmra_error=M.pmra_error,
                           pmdec_error=M.pmdec_error, pmra_pmdec_corr=M.pmra_pmdec_corr))
    g.add_cluster_frame(d4, p, pmra0=pm0[0], pmdec0=pm0[1])
    chk = float(np.max(np.abs(d4.muR.values - M.muR.values)))
    sec = (M.p_mem > 0.9).values
    off = np.array([np.median((M.pmra_3 - M.pmra)[sec]), np.median((M.pmdec_3 - M.pmdec)[sec])])
    d3 = pd.DataFrame(dict(ra=M.ra, dec=M.dec, pmra=M.pmra_3, pmdec=M.pmdec_3, pmra_error=M.pmra_error_3,
                           pmdec_error=M.pmdec_error_3, pmra_pmdec_corr=M.pmra_pmdec_corr_3))
    # field likelihood: DR4 XD model, DR3 errors, PMs relative to the DR4 frame pm0
    g.add_cluster_frame(d3, p, pmra0=pm0[0], pmdec0=pm0[1])
    S = np.c_[d3.cxx + floor ** 2, d3.cxy, d3.cyy + floor ** 2]
    fit = dict(m=xd["m"], T=xd["T"], s2=xd["s2"], w=xd["w"])
    q3, _, logLf3 = g.xd_component_loglik(d3[["mux", "muy"]].values, S, M.rbin.values, M.cell.values, fit)
    g.add_cluster_frame(d3, p, pmra0=pm0[0] + off[0], pmdec0=pm0[1] + off[1])
    for c in ("muR", "muT", "cRR", "cRT", "cTT"):
        M[c + "_4"] = d4[c].values
        M[c + "_3"] = d3[c].values
    M["logLf_4"] = M.logLf.values
    M["logLf_3"] = logLf3
    M["p_mem_3"] = q3[:, 0]
    return M, chk, off


def local_density(M, p, rad_as=5.0):
    """Crowding around each star: DR4 sources with a proper motion within rad_as arcsec, per arcmin^2."""
    raw = pd.read_csv(os.path.join(g.RAW, "gaia_dr4", "NGC104_gaia_source.csv.gz"), usecols=["ra", "dec"])
    x, y = g.sky_to_xy(raw.ra.values, raw.dec.values, p["ra0"], p["dec0"])
    k = np.hypot(x, y) * 60 < RMAX + 0.5
    from scipy.spatial import cKDTree
    t = cKDTree(np.c_[x[k], y[k]] * 3600)
    n = t.query_ball_point(np.c_[M.x.values, M.y.values] * 3600, rad_as, return_length=True) - 1
    return n / (np.pi * (rad_as / 60) ** 2)  # sources per arcmin^2 (DR4 gaia_source with a PM)


def fit_bin(s, rel):
    """Dispersions and mean motion of one ring from the DR3 (rel = "3") or DR4 ("4") proper motions."""
    return g.fit_pm_bin(s["muR_" + rel].values, s["muT_" + rel].values, s["cRR_" + rel].values,
                        s["cRT_" + rel].values, s["cTT_" + rel].values, logLf=s["logLf_" + rel].values,
                        eta0=float(np.clip(s.p_mem.mean(), 0.01, 0.99)), w_init=s.p_mem.values)


def profiles(M, sel, edges, kv, nboot, rng, tag):
    """Dispersion profiles from both releases for the SAME stars, ring by ring.

    Because the stars are shared, the errors of DR4 - DR3 are found by a paired bootstrap (nboot
    resamplings of the stars; 0 skips it). Dispersions are given in mas/yr and, with kv, in km/s.
    """
    rows = []
    for r0, r1 in edges:
        s = M[sel & (M.R >= r0) & (M.R < r1)]
        row = dict(sample=tag, r0=r0, r1=r1, R=float(np.median(s.R[s.p_mem > 0.5])), n=len(s),
                   n_mem=int((s.p_mem > 0.5).sum()))
        fits = {}
        for rel in ("3", "4"):
            f = fit_bin(s, rel)
            fits[rel] = f
            for k in ("eta", "sR", "sT", "e_sR", "e_sT", "ratio", "e_ratio", "mR", "mT"):
                row[f"{k}_dr{rel}"] = f[k]
            for k in ("sR", "sT", "e_sR", "e_sT"):
                row[f"{k}_kms_dr{rel}"] = f[k] * kv
        if nboot:
            b = []
            for _ in range(nboot):
                ss = s.iloc[rng.integers(0, len(s), len(s))]
                f3, f4 = fit_bin(ss, "3"), fit_bin(ss, "4")
                b.append([f4["sR"] - f3["sR"], f4["sT"] - f3["sT"], f4["ratio"] - f3["ratio"]])
            b = np.array(b)
            row["e_dsR_kms"], row["e_dsT_kms"] = np.std(b[:, 0]) * kv, np.std(b[:, 1]) * kv
            row["e_dratio"] = np.std(b[:, 2])
        row["dsR_kms"] = (fits["4"]["sR"] - fits["3"]["sR"]) * kv
        row["dsT_kms"] = (fits["4"]["sT"] - fits["3"]["sT"]) * kv
        row["dratio"] = fits["4"]["ratio"] - fits["3"]["ratio"]
        rows.append(row)
        print(f"  [{tag}] {r0:5.2f}-{r1:5.2f}' n={len(s):5d}  sR {row['sR_kms_dr3']:.2f}/{row['sR_kms_dr4']:.2f}  "
              f"sT {row['sT_kms_dr3']:.2f}/{row['sT_kms_dr4']:.2f}  ratio {row['ratio_dr3']:.3f}/{row['ratio_dr4']:.3f}",
              flush=True)
    return pd.DataFrame(rows)


def diff_stats(D, col, edges, kv):
    """Per-star DR4 - DR3 proper-motion differences in bins of `col` (radius, magnitude or density).

    Gives the mean (systematic shift), the robust scatter, and the scatter divided by the quoted
    errors (zR, zT). zR = 1 would mean independent, correctly estimated errors; z_nested is the value
    expected if DR4 contains all the DR3 data.
    """
    rows = []
    for a, b in edges:
        s = D[(D[col] >= a) & (D[col] < b)]
        if len(s) < 30:
            continue
        dR, dT = s.dR.values, s.dT.values
        e2R, e2T = s.cRR_3 + s.cRR_4, s.cTT_3 + s.cTT_4
        n2R, n2T = s.cRR_3 - s.cRR_4, s.cTT_3 - s.cTT_4
        rows.append(dict(
            lo=a, hi=b, x=float(np.median(s[col])), n=len(s),
            mean_dR_kms=np.mean(dR) * kv, e_mean_dR_kms=rstd(dR) / np.sqrt(len(s)) * kv,
            mean_dT_kms=np.mean(dT) * kv, e_mean_dT_kms=rstd(dT) / np.sqrt(len(s)) * kv,
            rstd_dR_kms=rstd(dR) * kv, rstd_dT_kms=rstd(dT) * kv,
            e_rstd_kms=rstd(dR) / np.sqrt(2 * (len(s) - 1)) * 1.25 * kv,
            med_err_quad_R_kms=np.sqrt(np.median(e2R)) * kv, med_err_quad_T_kms=np.sqrt(np.median(e2T)) * kv,
            med_e3R_kms=np.sqrt(np.median(s.cRR_3)) * kv, med_e4R_kms=np.sqrt(np.median(s.cRR_4)) * kv,
            # error-scale test: robust std of the normalised difference
            zR=rstd(dR / np.sqrt(e2R)), zT=rstd(dT / np.sqrt(e2T)),
            # expectation if DR4 contained all DR3 data (fully nested, optimal estimators):
            # var(Delta) = e3^2 - e4^2  ->  z = sqrt((e3^2 - e4^2)/(e3^2 + e4^2))
            z_nestedR=float(np.sqrt(np.median(np.clip(n2R, 0, None) / e2R))),
            z_nestedT=float(np.sqrt(np.median(np.clip(n2T, 0, None) / e2T))),
            # sample covariance of DR3 value with the difference (0 if DR4 = DR3 + indep. noise)
            covR_3d=float(np.cov(s.muR_3, dR)[0, 1] * kv ** 2), covT_3d=float(np.cov(s.muT_3, dT)[0, 1] * kv ** 2),
        ))
    return pd.DataFrame(rows)


def load_vb21():
    """Published EDR3 dispersion profile of 47 Tuc (Vasiliev & Baumgardt 2021): R in arcmin, sigma in km/s."""
    rows = []
    with open(os.path.join(g.RAW, "baumgardt", "rv.dat")) as fh:
        for line in fh:
            t = line.split()
            if line.startswith("NGC 104 ") and len(t) >= 7 and t[6] == "VB21":
                rows.append([float(t[2]) / 60, float(t[3]), float(t[4]), float(t[5])])
    return pd.DataFrame(rows, columns=["R", "sig", "ep", "em"])


def main(nboot=40, seed=1):
    """Match the releases, compute the profiles and the per-star differences, and write tables and figures."""
    p = g.cluster_params("NGC104")
    kv = p["kms_per_masyr"]
    rng = np.random.default_rng(seed)
    summ = dict(date="2026-12-04", kms_per_masyr=kv)
    G, xd, D3, NB = load(p)
    M = match(G, D3, NB, p, summ)
    base, strict = dr3_quality(M)
    summ["n_matched_kin"] = len(M)
    summ["n_matched_pass_dr3_base"] = int(base.sum())
    summ["n_matched_pass_dr3_strict"] = int(strict.sum())
    M, chk, off = frames(M, p, xd)
    summ["dr4_frame_reproduction_max_abs_dmuR"] = chk
    summ["dr3_minus_dr4_systemic_pm_masyr"] = off.tolist()
    M["dens"] = local_density(M, p)
    print(json.dumps(summ, indent=1), flush=True)

    prof = pd.read_csv(os.path.join(g.INTERIM, "NGC104_prof_gaia.csv"))
    edges = [(a, b) for a, b in zip(prof.r0, prof.r1) if b <= RMAX]
    summ["n_matched_members_base_in_annuli"] = int((base & (M.p_mem > 0.5) & (M.R >= edges[0][0]) & (M.R < edges[-1][1])).sum())
    summ["n_matched_members_strict_in_annuli"] = int((strict & (M.p_mem > 0.5) & (M.R >= edges[0][0]) & (M.R < edges[-1][1])).sum())
    P = profiles(M, base, edges, kv, nboot, rng, "base")
    Ps = profiles(M, strict, edges, kv, 0, rng, "strict")
    PP = pd.concat([P, Ps], ignore_index=True)
    g.save_csv(PP, os.path.join(g.INTERIM, "NGC104_edr3_dr4_prof.csv"))

    # ------------------------------------------------------------- per-star differences
    D = M[base & (M.p_mem > 0.9) & (M.p_mem_3 > 0.9)].copy()
    D["dR"], D["dT"] = D.muR_4 - D.muR_3, D.muT_4 - D.muT_3
    D["G"] = D.phot_g_mean_mag
    # 5-sigma clip of gross outliers (mismatches/binaries) for the moment statistics
    z = np.hypot(D.dR, D.dT) / np.sqrt(0.5 * (D.cRR_3 + D.cTT_3 + D.cRR_4 + D.cTT_4))
    summ["n_diff_members"] = len(D)
    summ["n_diff_clipped_5sig"] = int((z > 5).sum())
    D = D[z <= 5]
    dR_ = diff_stats(D, "R", edges, kv)
    dG_ = diff_stats(D, "G", list(zip(np.arange(11.5, 19, 0.5), np.arange(12, 19.5, 0.5))), kv)
    qd = np.quantile(D.dens, np.linspace(0, 1, 9))
    dD_ = diff_stats(D, "dens", list(zip(qd[:-1], qd[1:] + 1e-9)), kv)
    for nm, t in (("R", dR_), ("G", dG_), ("dens", dD_)):
        g.save_csv(t, os.path.join(g.INTERIM, f"NGC104_edr3_dr4_diff_{nm}.csv"))
    # radial-vs-tangential split of the differences, inside vs outside the feature
    for lab, (a, b) in (("R_3.5_8", (3.5, 8.0)), ("R_8_16", (8.0, 16.0)), ("R_lt_3.5", (0, 3.5))):
        s = D[(D.R >= a) & (D.R < b)]
        summ[f"diff_{lab}"] = dict(
            n=len(s), rstd_dR_kms=rstd(s.dR) * kv, rstd_dT_kms=rstd(s.dT) * kv,
            std_dR_kms=float(np.std(s.dR) * kv), std_dT_kms=float(np.std(s.dT) * kv),
            zR=rstd(s.dR / np.sqrt(s.cRR_3 + s.cRR_4)), zT=rstd(s.dT / np.sqrt(s.cTT_3 + s.cTT_4)),
            mean_dR_kms=float(np.mean(s.dR) * kv), mean_dT_kms=float(np.mean(s.dT) * kv),
            med_e3_kms=float(np.sqrt(np.median(s.cRR_3)) * kv), med_e4_kms=float(np.sqrt(np.median(s.cRR_4)) * kv),
            # sample-variance identity: var(mu4) - var(mu3) = var(D) + 2 cov(mu3, D)
            var4_minus_var3_R=float((np.var(s.muR_4) - np.var(s.muR_3)) * kv ** 2),
            var4_minus_var3_T=float((np.var(s.muT_4) - np.var(s.muT_3)) * kv ** 2),
            varD_R=float(np.var(s.dR) * kv ** 2), varD_T=float(np.var(s.dT) * kv ** 2),
            err2_4_minus_3_R=float(np.mean(s.cRR_4 - s.cRR_3) * kv ** 2),
            err2_4_minus_3_T=float(np.mean(s.cTT_4 - s.cTT_3) * kv ** 2))
    # weighted mean of the paired sigma differences over the feature
    f = P[(P.R >= 3.5) & (P.R < 8)]
    for c in ("dsR_kms", "dsT_kms", "dratio"):
        if "e_" + c in f:
            w = 1 / f["e_" + c] ** 2
            summ[f"feature_3.5_8_{c}"] = [float(np.sum(w * f[c]) / w.sum()), float(1 / np.sqrt(w.sum()))]
    for rel in ("3", "4"):
        for lab, sub in (("3.5_8", f), ("8_16", P[(P.R >= 8) & (P.R < 16)])):
            w = 1 / sub[f"e_ratio_dr{rel}"] ** 2
            summ[f"ratio_wmean_{lab}_dr{rel}"] = [float(np.sum(w * sub[f"ratio_dr{rel}"]) / w.sum()),
                                                  float(1 / np.sqrt(w.sum()))]
    # crowding test: a crowding systematic should grow towards faint G
    gs = []
    for (a, b) in ((3.5, 8.0), (8.0, 16.0)):
        for (g0, g1) in ((0, 17), (17, 18), (18, 19)):
            s = M[base & (M.R >= a) & (M.R < b) & (M.phot_g_mean_mag >= g0) & (M.phot_g_mean_mag < g1)]
            row = dict(Rlo=a, Rhi=b, Glo=g0, Ghi=g1, n=len(s))
            for rel in ("3", "4"):
                ft = fit_bin(s, rel)
                row.update({f"sR_kms_dr{rel}": ft["sR"] * kv, f"e_sR_kms_dr{rel}": ft["e_sR"] * kv,
                            f"sT_kms_dr{rel}": ft["sT"] * kv, f"e_sT_kms_dr{rel}": ft["e_sT"] * kv,
                            f"ratio_dr{rel}": ft["ratio"], f"e_ratio_dr{rel}": ft["e_ratio"]})
            gs.append(row)
    gs = pd.DataFrame(gs)
    g.save_csv(gs, os.path.join(g.INTERIM, "NGC104_edr3_dr4_gsplit.csv"))
    print(gs.round(3).to_string(index=False))
    vb = load_vb21()
    for rel in ("3", "4"):
        s1 = np.sqrt(0.5 * (f[f"sR_kms_dr{rel}"] ** 2 + f[f"sT_kms_dr{rel}"] ** 2))
        vbi = np.interp(np.log(f.R), np.log(vb.R), vb.sig)
        summ[f"feature_3.5_8_mean_sigma1D_minus_VB21_dr{rel}"] = float(np.mean(s1 - vbi))
        summ[f"feature_3.5_8_mean_sR_minus_VB21_dr{rel}"] = float(np.mean(f[f"sR_kms_dr{rel}"] - vbi))
        summ[f"feature_3.5_8_mean_sT_minus_VB21_dr{rel}"] = float(np.mean(f[f"sT_kms_dr{rel}"] - vbi))
    with open(os.path.join(g.INTERIM, "NGC104_edr3_dr4_summary.json"), "w") as fh:
        json.dump(summ, fh, indent=1, default=float)
    print(json.dumps(summ, indent=1, default=float))
    figures(p, P, Ps, prof[prof.r1 <= RMAX], vb, dR_, dG_, dD_)


def figures(p, P, Ps, prof_full, vb, dR_, dG_, dD_):
    """Draw edr3_vs_dr4_profiles.png (dispersion profiles of the same stars in both releases) and
    edr3_vs_dr4_diffs.png (per-star differences against radius, magnitude and crowding).
    """
    figd = os.path.join(g.FIGDIR, "NGC104")
    os.makedirs(figd, exist_ok=True)
    rh = p["rhl_arcmin"]

    def deco(ax):
        """Common look of the profile panels: log radius, the 3.5-8 arcmin zone shaded, r_h dashed."""
        ax.set_xscale("log")
        ax.axvspan(3.5, 8, color="#eeeeee", zorder=0, lw=0)
        ax.axvline(rh, color="#999999", ls="--", lw=1)
        ax.grid(alpha=0.25, lw=0.6)

    fig, axs = plt.subplots(4, 1, figsize=(7, 12), sharex=True)
    dx = 1.015
    for ax, c, lab in ((axs[0], "sR", r"radial on sky  $\sigma_R$ [km/s]"), (axs[1], "sT", r"tangential on sky  $\sigma_T$ [km/s]")):
        ax.errorbar(prof_full.R, prof_full[c + "_kms"], prof_full["e_" + c + "_kms"], fmt="s", ms=4, mfc="white",
                    color=C["full"], label="DR4, full sample")
        ax.errorbar(P.R / dx, P[c + "_kms_dr3"], P["e_" + c + "_kms_dr3"], fmt="o", ms=5, color=C["dr3"],
                    label="DR3, matched stars")
        ax.errorbar(P.R * dx, P[c + "_kms_dr4"], P["e_" + c + "_kms_dr4"], fmt="o", ms=5, color=C["dr4"],
                    label="DR4, matched stars")
        ax.plot(Ps.R, Ps[c + "_kms_dr3"], "x", ms=6, color=C["dr3"], label="DR3, matched stars, strict quality cuts")
        ax.errorbar(vb.R, vb.sig, [vb.em, vb.ep], fmt="_", ms=10, color=C["ref"], label="published: EDR3, Vasiliev & Baumgardt 2021 (R and T averaged)")
        ax.set_ylabel(lab)
        deco(ax)
    axs[0].legend(fontsize=8)
    axs[0].set_title("47 Tuc: proper-motion dispersions of the same stars in Gaia DR3 and DR4", fontsize=10)
    ax = axs[2]
    ax.errorbar(P.R / dx, P.ratio_dr3, P.e_ratio_dr3, fmt="o", ms=5, color=C["dr3"], label="DR3, matched stars")
    ax.errorbar(P.R * dx, P.ratio_dr4, P.e_ratio_dr4, fmt="o", ms=5, color=C["dr4"], label="DR4, matched stars")
    ax.axhline(1, color="#999999", lw=1)
    ax.set_ylabel(r"$\sigma_T/\sigma_R$  (> 1 tangential)")
    ax.legend(fontsize=8)
    deco(ax)
    ax = axs[3]
    ax.errorbar(P.R / dx, P.dsR_kms, P.e_dsR_kms, fmt="o", ms=5, color=C["dr4"], label=r"$\Delta\sigma_R$")
    ax.errorbar(P.R * dx, P.dsT_kms, P.e_dsT_kms, fmt="D", ms=4, mfc="white", color=C["dr3"], label=r"$\Delta\sigma_T$")
    ax.axhline(0, color="#999999", lw=1)
    ax.set_ylabel(r"$\sigma_{\rm DR4}-\sigma_{\rm DR3}$ [km/s]" + "\n(paired bootstrap errors)")
    ax.set_xlabel("projected radius R [arcmin]   (shaded: 3.5–8 arcmin; dashed: half-light radius)")
    ax.legend(fontsize=8)
    deco(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "edr3_vs_dr4_profiles.png"), dpi=130)
    plt.close(fig)

    fig, axs = plt.subplots(3, 3, figsize=(14, 11))
    for j, (t, xl, logx) in enumerate(((dR_, "projected radius R [arcmin]", True), (dG_, "magnitude G [mag]", False),
                                        (dD_, r"local density of DR4 sources [arcmin$^{-2}$]", True))):
        ax = axs[0, j]
        ax.errorbar(t.x, t.rstd_dR_kms, t.e_rstd_kms, fmt="o-", ms=5, color=C["dr4"], label="radial")
        ax.errorbar(t.x, t.rstd_dT_kms, t.e_rstd_kms, fmt="D-", ms=4, mfc="white", color=C["dr3"], label="tangential")
        ax.plot(t.x, t.med_err_quad_R_kms, ":", color=C["ref"], label=r"quoted errors, independent data: $\sqrt{e_3^2+e_4^2}$")
        ax.plot(t.x, np.sqrt(np.clip(t.med_e3R_kms ** 2 - t.med_e4R_kms ** 2, 0, None)), "--", color=C["ref"],
                label=r"quoted errors, DR4 contains DR3: $\sqrt{e_3^2-e_4^2}$")
        ax.set_ylabel("scatter of DR4 − DR3 [km/s]")
        ax2 = axs[1, j]
        ax2.plot(t.x, t.zR, "o-", ms=5, color=C["dr4"], label="radial")
        ax2.plot(t.x, t.zT, "D-", ms=4, mfc="white", color=C["dr3"], label="tangential")
        ax2.plot(t.x, t.z_nestedR, "--", color=C["ref"], label="expected if DR4 contains DR3")
        ax2.axhline(1, color="#999999", lw=1)
        ax2.set_ylabel(r"scatter of (DR4 $-$ DR3) / $\sqrt{e_3^2+e_4^2}$")
        ax3 = axs[2, j]
        ax3.errorbar(t.x, t.mean_dR_kms, t.e_mean_dR_kms, fmt="o-", ms=5, color=C["dr4"], label="radial")
        ax3.errorbar(t.x, t.mean_dT_kms, t.e_mean_dT_kms, fmt="D-", ms=4, mfc="white", color=C["dr3"],
                     label="tangential")
        ax3.axhline(0, color="#999999", lw=1)
        ax3.set_ylabel("mean of DR4 − DR3 [km/s]")
        ax3.set_xlabel(xl)
        for a in (ax, ax2, ax3):
            if logx:
                a.set_xscale("log")
                a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            if j == 0:
                a.axvspan(3.5, 8, color="#eeeeee", zorder=0, lw=0)
            a.grid(alpha=0.25, lw=0.6)
            a.legend(fontsize=8)
    axs[0, 1].set_title("47 Tuc members: proper motion of each star in DR4 minus DR3")
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "edr3_vs_dr4_diffs.png"), dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nboot", type=int, default=40)
    a = ap.parse_args()
    main(a.nboot)
