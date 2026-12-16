"""Phase D: the Gaia DR4 crowded-field reduction of the 47 Tuc core.

Usage:  .venv/Scripts/python scripts/prepare_crowded.py NGC104
Needs data/interim/NGC104_gaia_xd.npz and _gaia_summary.json (prepare_gaia.py).

What it does
  * cluster frame + perspective correction (same systemic PM as the gaia_source fit)
  * quality flags, membership probabilities from the gaia_source XD model
  * comparison with gaia_source: radial coverage, source density, PM precision,
    PM differences for sources present in both (same source_id), unmatched sources
Outputs (data/interim/):
  NGC104_crowded.csv.gz, NGC104_crowded_cuts.csv, NGC104_crowded_compare.csv,
  NGC104_crowded_summary.json
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import gcdata as g  # noqa: E402


def run(name):
    """Prepare the Gaia DR4 crowded-field table of one cluster.

    Steps: quality cuts; membership with the model already fitted to gaia_source; correction of the
    magnitude-dependent proper-motion zero point measured from members at 4-16 arcmin; star-by-star
    comparison with gaia_source in rings. Writes data/interim/<cluster>_crowded*.
    """
    p = g.cluster_params(name)
    gn = p["gaia_name"]
    base = os.path.join(g.INTERIM, gn)
    xd = np.load(base + "_gaia_xd.npz")
    s = json.load(open(base + "_gaia_summary.json"))
    C = pd.read_csv(os.path.join(g.RAW, "gaia_dr4", f"{gn}_crowded_field.csv.gz"))
    n0 = len(C)
    C = C[C.pmra.notna()].copy()
    g.add_cluster_frame(C, p, pmra0=s["pmra0_fit"], pmdec0=s["pmdec0_fit"])
    # quality selection
    e1d = np.sqrt(0.5 * (C.pmra_error ** 2 + C.pmdec_error ** 2))
    cuts = [
            ("astrometric_params == 95", C.astrometric_params == 95),
            ("is_spurious == False", C.is_spurious == False),  # noqa: E712
            ("G < 19", C.phot_g_mean_mag < 19),
            ("|plx - 1/D| < 3 sqrt(e_plx^2 + 0.02^2)",
             np.abs(C.parallax - 1 / p["D"]) < 3 * np.hypot(C.parallax_error, 0.02)),
            ("1D PM error < 0.3 mas/yr", e1d < 0.3)]
    mask = np.ones(len(C), bool)
    rows = [("all crowded-field sources", n0, 0), ("has a PM (5/6-parameter solution)", len(C), n0 - len(C))]
    for nm, c in cuts:
        new = mask & np.asarray(c)
        rows.append((nm, int(new.sum()), int(mask.sum() - new.sum())))
        mask = new
    C["pass_kin"] = mask
    tab = pd.DataFrame(rows, columns=["cut", "n_remaining", "n_removed"])
    print(tab.to_string(index=False))
    # membership with the gaia_source XD model
    redges, nsec = xd["redges"], int(xd["nsec"])
    rb = np.clip(np.searchsorted(redges, C.R.values) - 1, 0, len(redges) - 2)
    sec = np.clip((C.PA.values / (360.0 / nsec)).astype(int), 0, nsec - 1)
    fl = float(xd["floor"])
    S = np.c_[C.cxx + fl ** 2, C.cxy, C.cyy + fl ** 2]
    fit = dict(m=xd["m"], T=xd["T"], s2=xd["s2"], w=xd["w"])
    q, logL, logLf = g.xd_component_loglik(C[["mux", "muy"]].values, S, rb, rb * nsec + sec, fit)
    C["p_mem"], C["logLf"] = q[:, 0], logLf
    # magnitude-dependent PM zero point of the crowded-field solutions: measured from members
    # at 4' < R < 16' (where gaia_source is precise and the cluster mean is known), in 0.5-mag
    # bins, interpolated in G and subtracted (in the x/y frame; R and T recomputed).
    zsel = (C.R > 4) & (C.R < 16) & (C.p_mem > 0.5) & C.pass_kin
    gb = np.arange(11.0, 19.01, 0.5)
    gc, zx, zy = [], [], []
    for a, b in zip(gb[:-1], gb[1:]):
        t = C[zsel & (C.phot_g_mean_mag >= a) & (C.phot_g_mean_mag < b)]
        if len(t) >= 20:
            gc.append(0.5 * (a + b))
            zx.append(np.median(t.mux))
            zy.append(np.median(t.muy))
    C["zp_x"] = np.interp(C.phot_g_mean_mag, gc, zx)
    C["zp_y"] = np.interp(C.phot_g_mean_mag, gc, zy)
    C["mux"] -= C.zp_x
    C["muy"] -= C.zp_y
    g.rot_to_RT(C)
    q, logL, logLf = g.xd_component_loglik(C[["mux", "muy"]].values, S, rb, rb * nsec + sec, fit)
    C["p_mem"], C["logLf"] = q[:, 0], logLf
    zp_table = pd.DataFrame(dict(G=gc, zp_x=zx, zp_y=zy))
    print("crowded-field PM zero point vs G (mas/yr):")
    print(zp_table.round(3).to_string(index=False))
    # ---- comparison with gaia_source ---------------------------------------------
    G = pd.read_csv(os.path.join(g.RAW, "gaia_dr4", f"{gn}_gaia_source.csv.gz"),
                    usecols=["source_id", "ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error",
                             "phot_g_mean_mag", "astrometry_origin", "ruwe", "unreliable_astrometry",
                             "ipd_frac_multi_peak", "astrometric_excess_noise"])
    G = G[G.phot_g_mean_mag < 19]
    x, y = g.sky_to_xy(G.ra.values, G.dec.values, p["ra0"], p["dec0"])
    G["R"] = np.hypot(x, y) * 60
    G = G[G.R < C.R.max()]
    G["good"] = (G.astrometry_origin == "all_source_astrometry") & (G.unreliable_astrometry == False) & \
                (G.ruwe < 1.3) & (G.ipd_frac_multi_peak <= 2) & (G.astrometric_excess_noise < 0.5)  # noqa: E712
    # positional match (0.2 arcsec; both catalogues at epoch J2017.5). Only a minority of
    # crowded-field sources share a source_id with gaia_source, so match by position.
    G = G.reset_index(drop=True)
    idx, sep = g.crossmatch(C.ra.values, C.dec.values, G.ra.values, G.dec.values, 0.2, p["ra0"], p["dec0"])
    in_gs = pd.Series(idx >= 0, index=C.index)
    C["in_gaia_source"] = in_gs
    C["same_source_id"] = C.source_id.isin(G.source_id)
    C["gs_idx"] = idx
    redg = [0, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 48]
    rows = []
    mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v))) if len(v) > 5 else np.nan
    M = C[C.gs_idx >= 0].copy()
    Gm = G.iloc[M.gs_idx.values]
    for c in ("pmra", "pmdec", "pmra_error", "good"):
        M[c + "_gs"] = Gm[c].values
    for a, b in zip(redg[:-1], redg[1:]):
        area = np.pi * (b * b - a * a)
        c = C[(C.R >= a) & (C.R < b) & (C.phot_g_mean_mag < 19)]
        gg = G[(G.R >= a) & (G.R < b)]
        mm = M[(M.R >= a) & (M.R < b) & (M.phot_g_mean_mag < 19) & (M.phot_g_mean_mag > 17) & (M.p_mem > 0.5)]
        rows.append(dict(
            R0=a, R1=b,
            dens_crowded_G19=len(c) / area, dens_crowded_kin=int(c.pass_kin.sum()) / area,
            dens_gs_G19=len(gg) / area, dens_gs_good=int(gg.good.sum()) / area,
            frac_crowded_not_in_gs=float((~c.in_gaia_source).mean()) if len(c) else np.nan,
            frac_matched_flag=float(c.matched.mean()) if len(c) else np.nan,
            epm_crowded_G17_18=float(np.median(c.pmra_error[(c.phot_g_mean_mag > 17) & (c.phot_g_mean_mag < 18)])) if len(c) else np.nan,
            epm_gs_G17_18=float(np.median(gg.pmra_error[(gg.phot_g_mean_mag > 17) & (gg.phot_g_mean_mag < 18)])) if len(gg) else np.nan,
            n_both_mem_G17_19=len(mm),
            rms_dpmra_both=mad(mm.pmra - mm.pmra_gs),
            med_dpmra_both=float(np.median(mm.pmra - mm.pmra_gs)) if len(mm) else np.nan,
            z_dpmra_both=mad((mm.pmra - mm.pmra_gs) / np.hypot(mm.pmra_error, mm.pmra_error_gs)),
        ))
    cmp_ = pd.DataFrame(rows)
    print(cmp_.round(3).to_string(index=False))
    # magnitude-dependent PM zero point (members, R 4-16')
    mz = C[(C.R > 4) & (C.R < 16) & (C.p_mem > 0.5)]
    zp = mz.groupby(pd.cut(mz.phot_g_mean_mag, [0, 13, 15, 16, 17, 18, 19]), observed=True).agg(
        n=("pmra", "size"), med_pmra=("pmra", "median"), med_pmdec=("pmdec", "median")).reset_index()
    zp["phot_g_mean_mag"] = zp["phot_g_mean_mag"].astype(str)
    print(zp.to_string(index=False))
    summ = dict(n_rows=n0, n_pm=len(C), R_max=float(C.R.max()), n_kin=int(mask.sum()),
                n_mem_kin=int((C.pass_kin & (C.p_mem > 0.5)).sum()),
                n_not_in_gaia_source=int((~in_gs).sum()), n_same_source_id=int(C.same_source_id.sum()), n_matched_false=int((C.matched == False).sum()),  # noqa: E712
                n_not_in_gaia_source_G19=int((~in_gs & (C.phot_g_mean_mag < 19)).sum()),
                mag_zero_point=zp.to_dict(orient="records"), zp_correction=zp_table.to_dict(orient="records"))
    print(json.dumps(summ, indent=1, default=float))
    cols = ["source_id", "ra", "dec", "x", "y", "R", "R_pc", "PA", "parallax", "parallax_error", "pmra", "pmdec",
            "pmra_error", "pmdec_error", "mux", "muy", "muR", "muT", "cxx", "cxy", "cyy", "cRR", "cRT", "cTT",
            "phot_g_mean_mag", "astrometric_excess_noise", "astrometric_gof_al", "is_spurious", "matched",
            "in_gaia_source", "pass_kin", "p_mem", "logLf"]
    g.save_csv(C[cols], base + "_crowded.csv.gz", compression="gzip")
    tab.to_csv(base + "_crowded_cuts.csv", index=False)
    g.save_csv(cmp_, base + "_crowded_compare.csv")
    with open(base + "_crowded_summary.json", "w") as fh:
        json.dump(summ, fh, indent=1, default=float)


if __name__ == "__main__":
    run(sys.argv[1])
