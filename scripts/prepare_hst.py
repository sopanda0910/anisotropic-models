"""Phase D: HST HACKS (Libralato et al. 2022) relative proper motions.

Usage:  .venv/Scripts/python scripts/prepare_hst.py NGC6752
Needs data/interim/<name>_gaia.csv.gz (for the Gaia <-> HST error test).

Reads the PM catalogue and the ACS/WFC F606W and F814W photometric catalogues with the
largest coverage, applies a quality selection (documented in docs/DATA.md), puts stars
into the cluster frame (R, PA, muR, muT; relative PMs, no perspective term needed) and
fits a broad field Gaussian (for mixture fits of the dispersion).

Outputs (data/interim/):
  <name>_hst.csv.gz          all PM-catalogue stars with photometry, quality flags, frame
  <name>_hst_cuts.csv        cut sequence with counts
  <name>_hst_gaia_xmatch.csv.gz  Gaia DR4 x HST match (positions propagated to the HST epoch)
  <name>_hst_summary.json
"""
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import gcdata as g  # noqa: E402

PM_COLS = ["ra", "dec", "X", "Y", "pmra", "pmra_error", "pmdec", "pmdec_error", "chi2a", "chi2d",
           "ninit", "nused", "baseline", "rpmra", "erpmra", "rpmdec", "erpmdec", "flag", "id"]
PH_COLS = ["m", "rms", "qfit", "o", "nf", "nu", "radxs", "sky", "skyrms", "sat", "id"]


def hst_dir(p):
    """Folder into which the HST (HACKS) bundle of cluster p was unpacked."""
    base = os.path.join(g.RAW, "hst_hacks", p["hst_name"])
    sub = [d for d in glob.glob(os.path.join(base, "*")) if os.path.isdir(d)]
    return sub[0]


def best_phot(d, cl, filt):
    """Of the per-epoch photometry files in this filter, the one that measured the most stars."""
    best, nbest = None, -1
    for f in glob.glob(os.path.join(d, f"hlsp_hacks_hst_acs-wfc_{cl}_{filt}_v1.0_phot-catalog-ep*.txt")):
        m = np.loadtxt(f, comments="#", usecols=0)
        n = int((m != 0).sum())
        if n > nbest:
            best, nbest = f, n
    return best


def run(name):
    """From the HST (HACKS) catalogue to the quality-selected proper-motion sample of one cluster.

    Combines the proper-motion and photometry files, applies the quality cuts, defines the "bright"
    sample (comparable to Gaia G < 19) and the "faint" one (2 mag deeper), models the field as a broad
    Gaussian, and compares stars in common with Gaia to test the quoted errors. Writes
    data/interim/<cluster>_hst*.
    """
    p = g.cluster_params(name)
    d = hst_dir(p)
    cl = p["hst_name"]
    pmf = glob.glob(os.path.join(d, "*pm-catalog.txt"))[0]
    with open(pmf) as fh:
        head = "".join(line for line in fh if line.startswith("#"))
    epoch = float(re.search(r"reference epoch \(yr\) ~ ([0-9.]+)", head).group(1))
    zp = re.search(r"zero-point = \(([-0-9.]+)\+/-([0-9.]+),([-0-9.]+)\+/-([0-9.]+)\)", head)
    zp = [float(zp.group(i)) for i in range(1, 5)] if zp else None
    arr = np.loadtxt(pmf, comments="#")
    if arr.shape[1] == len(PM_COLS) - 1:
        # catalogues derived from Libralato+18 (e.g. NGC 362) have no correction-flag column
        arr = np.c_[arr[:, :-1], np.zeros(len(arr)), arr[:, -1]]
    P = pd.DataFrame(arr, columns=PM_COLS)
    phot = {}
    for filt in ("f606w", "f814w"):
        f = best_phot(d, cl, filt)
        phot[filt] = os.path.basename(f)
        a = np.loadtxt(f, comments="#")
        if a.shape[1] == 9:
            # Libralato+18-based catalogues (e.g. NGC 362): no sky rms, no saturation flag.
            # The data columns are (m, rms, qfit, o, radxs, nf, nu, sky, id) -- the header lists
            # radxs after nf/nu, but the values show it is column 5.
            F = pd.DataFrame(a, columns=["m", "rms", "qfit", "o", "radxs", "nf", "nu", "sky", "id"])
            F["skyrms"], F["sat"] = np.nan, 0.0
            F = F[PH_COLS]
        else:
            F = pd.DataFrame(a, columns=PH_COLS)
        assert np.all(F["id"].values == P["id"].values)
        s = filt[1:4]
        P[f"m{s}"], P[f"q{s}"], P[f"o{s}"], P[f"rx{s}"], P[f"sat{s}"] = F.m, F.qfit, F.o, F.radxs, F.sat
    print(f"[{name}] {len(P)} PM stars; epoch {epoch}; photometry {phot}")
    # ---- frame ----------------------------------------------------------------
    P["pmra_pmdec_corr"] = 0.0
    g.add_cluster_frame(P, p, pmra0=0.0, pmdec0=0.0, rv0=0.0)  # relative PMs: no perspective term
    # ---- quality selection -----------------------------------------------------
    e1d = np.sqrt(0.5 * (P.pmra_error ** 2 + P.pmdec_error ** 2))
    # error cut: 0.1 mas/yr (47 Tuc, NGC 6752), tightened for kinematically cold clusters to half
    # of Baumgardt's central dispersion, so that an error-scale mismatch (Gaia x HST test gives
    # ~1.3-1.5) biases the deconvolved sigma by < ~15% even in the outer HST field
    # baseline cut: 4 yr, or 90% of the median baseline for the shorter Libralato+18-based catalogues
    bcut = min(4.0, 0.9 * float(np.median(P.baseline)))
    sig0_mas = p["sig0"] / p["kms_per_masyr"]
    ecut = min(0.1, 0.5 * sig0_mas)
    # nearby, kinematically warm clusters with a short HST baseline (M4: only ~300 stars have
    # errors < 0.1 mas/yr) -- relax to a quarter of the central dispersion
    if (e1d < ecut).sum() < 0.1 * len(P) and 0.25 * sig0_mas > ecut:
        ecut = 0.25 * sig0_mas
    cuts = [
        ("F606W and F814W (ACS/WFC) measured, not saturated",
         (P.m606 > 0) & (P.m814 > 0) & (P.sat606 < 9) & (P.sat814 < 9)),
        ("QFIT > 0.95 in F606W and F814W", (P.q606 > 0.95) & (P.q814 > 0.95)),
        ("|RADXS| < 0.05 in both", (P.rx606.abs() < 0.05) & (P.rx814.abs() < 0.05)),
        ("neighbour flux fraction o < 0.5 in both", (P.o606 < 0.5) & (P.o814 < 0.5)),
        ("PM fit: N_used/N_init >= 0.85 and N_used >= 10", (P.nused / P.ninit >= 0.85) & (P.nused >= 10)),
        ("PM fit: reduced chi2 < 2.5 in both axes", (P.chi2a < 2.5) & (P.chi2d < 2.5)),
        (f"temporal baseline >= {bcut:.2f} yr", P.baseline >= bcut),
        (f"1D PM error < {ecut:.3f} mas/yr", e1d < ecut),
        ("|PM| < 5 mas/yr (gross outliers / field)", np.hypot(P.pmra, P.pmdec) < 5),
    ]
    mask = np.ones(len(P), bool)
    rows = [("all PM-catalogue stars", len(P), 0)]
    for nm, c in cuts:
        new = mask & np.asarray(c)
        rows.append((nm, int(new.sum()), int(mask.sum() - new.sum())))
        mask = new
    P["pass_q"] = mask
    # tracer samples: 'bright' (comparable to the Gaia G<19 sample) and 'faint' (for equipartition)
    # The limit is F606W < 19 for 47 Tuc and NGC 6752 (distance moduli 13.3, 13.1). For more
    # distant clusters it is shifted by the distance modulus difference, so that the bright
    # sample still reaches the turn-off region: m_lim = max(19, 19 + (DM - 13.3)).
    dm = 5 * np.log10(p["D"] * 100)
    mlim = max(19.0, round(19.0 + dm - 13.3, 1))
    P["bright"] = mask & (P.m606 < mlim)
    P["faint"] = mask & (P.m606 >= mlim) & (P.m606 < mlim + 2.0)
    rows.append((f"bright tracer sample: F606W < {mlim}", int(P["bright"].sum()), int(mask.sum() - P["bright"].sum())))
    tab = pd.DataFrame(rows, columns=["cut", "n_remaining", "n_removed"])
    print(tab.to_string(index=False))
    # ---- field component: broad Gaussian from stars far from the cluster mean ---------
    allq = P[(P.m606 > 0) & (P.nused >= 10)]
    far = allq[np.hypot(allq.mux, allq.muy) > 2.5]
    if len(far) >= 10:
        mf = far[["mux", "muy"]].median().values
        cf = np.cov(far[["mux", "muy"]].values.T) + np.eye(2) * 1.0
    else:
        mf, cf = np.zeros(2), np.eye(2) * 9.0
    P["logLf"] = g.logN2(P.mux - mf[0], P.muy - mf[1], P.cxx + cf[0, 0], P.cxy + cf[0, 1], P.cyy + cf[1, 1])
    # ---- Gaia cross-match ---------------------------------------------------------
    base = os.path.join(g.INTERIM, p["gaia_name"])
    G = pd.read_csv(base + "_gaia.csv.gz")
    G = G[G.R < P.R.max() * 1.05].copy()
    # The HACKS (ra, dec) turn out NOT to be at the stated reference epoch: they coincide with the
    # Gaia positions without any epoch propagation (median separation 0.00-0.04" for NGC 6752,
    # NGC 6397, M4, vs 0.05-0.17" when propagated). Propagating broke the match for high-PM
    # clusters (M4: 26 matches). We therefore match without propagation (dt = 0); the old
    # behaviour (dt = epoch - 2017.5) is recorded as a check.
    bright = G.phot_g_mean_mag < 18
    nm = {}
    for dt_try in (epoch - 2017.5, 0.0):
        ra_ = G.ra + G.pmra * dt_try / 3.6e6 / np.cos(np.deg2rad(G.dec))
        de_ = G.dec + G.pmdec * dt_try / 3.6e6
        i_, _ = g.crossmatch(ra_[bright].values, de_[bright].values, P.ra.values, P.dec.values, 0.1,
                             p["ra0"], p["dec0"])
        nm[round(dt_try, 2)] = int((i_ >= 0).sum())
    print(f"[{name}] Gaia(G<18) x HST matches within 0.1\" for dt = {nm}")
    dt = 0.0
    G["ra_h"] = G.ra + G.pmra * dt / 3.6e6 / np.cos(np.deg2rad(G.dec))
    G["dec_h"] = G.dec + G.pmdec * dt / 3.6e6
    idx, sep = g.crossmatch(G.ra_h.values, G.dec_h.values, P.ra.values, P.dec.values, 0.1, p["ra0"], p["dec0"])
    m = idx >= 0
    X = G[m].copy()
    H = P.iloc[idx[m]].reset_index(drop=True)
    for c in ["pmra", "pmdec", "pmra_error", "pmdec_error", "m606", "pass_q", "chi2a", "chi2d", "id"]:
        X["h_" + c] = H[c].values
    X["sep"] = sep[m]
    s = json.load(open(base + "_gaia_summary.json"))
    X["dpmra"] = (X.pmra - s["pmra0_fit"]) - X.h_pmra
    X["dpmdec"] = (X.pmdec - s["pmdec0_fit"]) - X.h_pmdec
    good = X.pass_astrom & X.h_pass_q & (X.p_mem > 0.9)
    Xg = X[good].copy()
    Xg["z_ra"] = (Xg.dpmra - Xg.dpmra.median()) / np.hypot(Xg.pmra_error, Xg.h_pmra_error)
    Xg["z_de"] = (Xg.dpmdec - Xg.dpmdec.median()) / np.hypot(Xg.pmdec_error, Xg.h_pmdec_error)
    mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
    zb = Xg.groupby(pd.cut(Xg.phot_g_mean_mag, [0, 15, 16, 17, 18, 19]), observed=True).agg(
        n=("z_ra", "size"), z_ra=("z_ra", mad), z_de=("z_de", mad),
        eG=("pmra_error", "median"), eH=("h_pmra_error", "median"),
        rms_dra=("dpmra", mad), rms_dde=("dpmdec", mad)).reset_index()
    zb["phot_g_mean_mag"] = zb["phot_g_mean_mag"].astype(str)
    print(f"[{name}] Gaia x HST: {m.sum()} matched, {good.sum()} good; "
          f"median offset (Gaia - systemic - HST) = ({Xg.dpmra.median():.4f}, {Xg.dpmdec.median():.4f}) mas/yr")
    print(zb.to_string(index=False))
    summ = dict(n_pm=len(P), epoch=epoch, xmatch_counts_by_dt=nm, bright_limit_f606w=mlim, error_cut_masyr=ecut, abs_zero_point=zp, phot=phot, n_quality=int(mask.sum()),
                n_bright=int(P.bright.sum()), n_faint=int(P.faint.sum()), R_max_arcmin=float(P.R.max()),
                field_mean=mf.tolist(), field_cov=cf.tolist(),
                n_gaia_match=int(m.sum()), n_gaia_match_good=int(good.sum()),
                gaia_minus_hst_median=[float(Xg.dpmra.median()), float(Xg.dpmdec.median())],
                z_scale_all=[float(mad(Xg.z_ra)), float(mad(Xg.z_de))], z_bins=zb.to_dict(orient="records"))
    tab.to_csv(os.path.join(g.INTERIM, f"{p['gaia_name']}_hst_cuts.csv"), index=False)
    cols = ["id", "ra", "dec", "x", "y", "R", "R_pc", "PA", "pmra", "pmdec", "pmra_error", "pmdec_error",
            "mux", "muy", "muR", "muT", "cxx", "cxy", "cyy", "cRR", "cRT", "cTT", "chi2a", "chi2d", "ninit",
            "nused", "baseline", "m606", "m814", "q606", "q814", "pass_q", "bright", "faint", "logLf"]
    g.save_csv(P[cols], base + "_hst.csv.gz", compression="gzip")
    g.save_csv(X, base + "_hst_gaia_xmatch.csv.gz", compression="gzip")
    with open(base + "_hst_summary.json", "w") as fh:
        json.dump(summ, fh, indent=1, default=float)


if __name__ == "__main__":
    run(sys.argv[1])
