"""Phase D: line-of-sight velocity catalogue (Gaia DR4 RVs + Baumgardt compilation).

Usage:  .venv/Scripts/python scripts/prepare_los.py NGC6752
Needs data/interim/<name>_gaia.csv.gz from prepare_gaia.py.

Outputs (data/interim/):
  <name>_los.csv.gz        one row per star (union of both sources) with perspective-
                           corrected velocity v_rel = v - v_persp (v_persp = projection of
                           the systemic 3D velocity on the star's line of sight), member and
                           binary flags, and which source the adopted velocity comes from
  <name>_los_xmatch.csv.gz Gaia DR4 <-> Baumgardt cross-match (0.5 arcsec) for zero-point checks
  <name>_los_summary.json  counts and zero-point offset
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import gcdata as g  # noqa: E402


# Alternative column order of some per-star files (found for NGC 5272 = M3, 2026-12-04):
#   RA DEC DCEN RV E_RV P_Mem NRV MJD P_Single  G +- e  B-R +- e  P_Mem_PM
# Its P_Mem is NOT the usual RV membership: it falls steeply with |v - v_sys| even for
# clear members (median 0.68 at |dv| < 5 km/s, 0.27 at 5-10 km/s, 0.02 at 15-20 km/s for M3,
# sigma_0 = 8 km/s), so a 0.5 threshold would cut the velocity wings and bias sigma low.
# P_Mem_PM behaves the same way (for |dv| < 10 km/s stars: quartiles 0.39 / 0.71 / 0.90; for
# |dv| > 60 km/s: all 0). For this format only, members are P_Mem > ALT_PMEM_MIN and
# P_Mem_PM > ALT_PMEM_MIN (or no PM): this removes the |dv| > ~20 km/s and PM non-members;
# the LOS profile fits keep their outlier component for the rest.
ALT_PMEM_MIN = 0.002


def read_baumgardt_rv(p):
    """Read Baumgardt's line-of-sight velocity compilation of cluster p into a table.

    Two file layouts exist; in the alternative one ("P_Mem NRV" in the header) the memberships are
    probabilities, turned here into 0 / 1 with the threshold ALT_PMEM_MIN.
    """
    path = os.path.join(g.RAW, "baumgardt", f"{p['bm_name']}.txt")
    rows = []
    with open(path) as fh:
        alt = "P_Mem NRV" in fh.readline()
        fh.seek(0)
        for i, line in enumerate(fh):
            if i < 2 or not line.strip():
                continue
            t = line.split()
            if alt:
                ra, dec, dcen, v, ev, pm_, nrv, mjd, ps = [float(x) for x in t[2:11]]
                G = float(t[11]) if len(t) >= 14 else np.nan
                BR = float(t[14]) if len(t) >= 17 else np.nan
                ppm = float(t[17]) if len(t) >= 18 else 9.999
                pm_ = 1.0 if pm_ > ALT_PMEM_MIN else 0.0
                ppm = ppm if ppm > 9 else (1.0 if ppm > ALT_PMEM_MIN else 0.0)
                rows.append([ra, dec, dcen, v, ev, nrv, mjd, ps, pm_, ppm, G, BR])
                continue
            nums = [float(v) for v in t[2:12]]
            G = float(t[12]) if len(t) >= 15 else np.nan
            BR = float(t[15]) if len(t) >= 18 else np.nan
            rows.append(nums + [G, BR])
    cols = ["ra", "dec", "dcen", "v", "ev", "nrv", "mjd", "p_single", "pmem_rv", "pmem_pm", "G", "bp_rp"]
    df = pd.DataFrame(rows, columns=cols)
    if alt:
        print(f"[{p['name']}] alternative per-star RV format: members = P_Mem, P_Mem_PM > {ALT_PMEM_MIN}")
    df.loc[df["pmem_pm"] > 9, "pmem_pm"] = np.nan   # 9.999 = no Gaia PM available
    df.loc[df["mjd"] > 99999, "mjd"] = np.nan
    return df


def run(name, max_sep=0.5):
    """Merge Gaia DR4 and Baumgardt line-of-sight velocities of one cluster into one catalogue.

    Matches the two lists within max_sep arcsec, measures the velocity zero point from stars in common
    and shifts Gaia to Baumgardt's, keeps the more precise value of each shared star, and removes the
    perspective term. Writes data/interim/<cluster>_los*.
    """
    p = g.cluster_params(name)
    base = os.path.join(g.INTERIM, p["gaia_name"])
    gaia = pd.read_csv(base + "_gaia.csv.gz")
    G = gaia[gaia["radial_velocity"].notna()].copy().reset_index(drop=True)
    # ---- Gaia DR4 RVs -----------------------------------------------------
    G["v"], G["ev"] = G["radial_velocity"], G["radial_velocity_error"]
    G["mem"] = (G["p_mem"] > 0.5) & G["pass_plx"]
    G["bin_flag"] = ((G["rv_renormalised_gof"] > 4) & (G["rv_nb_transits"] >= 10)) | \
                    (G["rv_single_outlier_probability"] > 0.5) | (G["rv_assumed_sb2"] == True)  # noqa: E712
    G["nss"] = G["has_systemic_rv"] == True  # noqa: E712  (RV is the binary's systemic velocity: keep)
    G.loc[G["nss"], "bin_flag"] = False
    # ---- Baumgardt compilation ---------------------------------------------
    B = read_baumgardt_rv(p)
    g.add_cluster_frame(B, p, pm=False)
    B["mem"] = (B["pmem_rv"] > 0.5) & ((B["pmem_pm"] > 0.5) | B["pmem_pm"].isna())
    B["bin_flag"] = (B["nrv"] > 1) & (B["p_single"] < 0.01)
    # ---- cross-match ---------------------------------------------------------
    idx, sep = g.crossmatch(G["ra"].values, G["dec"].values, B["ra"].values, B["dec"].values,
                            max_sep, p["ra0"], p["dec0"])
    G["bm_idx"] = idx
    G["bm_sep"] = np.where(idx >= 0, sep, np.nan)
    xm = G[idx >= 0][["source_id", "ra", "dec", "R", "phot_g_mean_mag", "grvs_mag", "v", "ev", "mem",
                      "bin_flag", "bm_sep", "rv_nb_transits"]].copy()
    bm = B.iloc[idx[idx >= 0]].reset_index(drop=True)
    for c in ["v", "ev", "nrv", "p_single", "pmem_rv", "pmem_pm", "mem", "bin_flag"]:
        xm["bm_" + c] = bm[c].values
    xm["dv"] = xm["v"] - xm["bm_v"]
    xm["edv"] = np.hypot(xm["ev"], xm["bm_ev"])
    good = xm["mem"] & xm["bm_mem"] & ~xm["bin_flag"] & ~xm["bm_bin_flag"] & (xm["ev"] < 2) & (xm["bm_ev"] < 2)
    w = 1 / xm.loc[good, "edv"] ** 2
    dv = xm.loc[good, "dv"]
    zp = float(np.median(dv))
    zp_wmean = float(np.sum(w * dv) / w.sum())
    zp_err = float(1.2533 * 1.4826 * np.median(np.abs(dv - zp)) / np.sqrt(good.sum()))
    z = (dv - zp) / xm.loc[good, "edv"]
    zscale = float(1.4826 * np.median(np.abs(z)))
    # in magnitude bins
    xmg = xm[good].copy()
    xmg["z"] = z
    zbins = xmg.groupby(pd.cut(xmg["grvs_mag"], [0, 10, 11, 12, 13, 14, 16]), observed=True).agg(
        n=("dv", "size"), med_dv=("dv", "median"),
        zscale=("z", lambda s: 1.4826 * np.median(np.abs(s - np.median(s))))).reset_index()
    zbins["grvs_mag"] = zbins["grvs_mag"].astype(str)
    print(f"[{name}] Gaia DR4 - Baumgardt: N={good.sum()}  median dv={zp:.3f}+-{zp_err:.3f}  "
          f"weighted mean={zp_wmean:.3f}  robust z-scale={zscale:.2f}")
    print(zbins.to_string(index=False))
    # ---- union catalogue --------------------------------------------------------
    # Baumgardt is the primary source; Gaia DR4 is added for stars not in it. For matched
    # stars we keep the more precise measurement (the two are not independent:
    # the compilation contains Gaia DR3 RVs, which share transits with DR4).
    G["v_zp"] = G["v"] - zp  # Gaia on the Baumgardt zero point
    recs = []
    matched_b = set(idx[idx >= 0].tolist())
    for i, r in B.iterrows():
        recs.append(dict(ra=r.ra, dec=r.dec, v=r.v, ev=r.ev, src="BM", mem=r.mem, bin_flag=r.bin_flag,
                         G=r.G, bp_rp=r.bp_rp, nrv=r.nrv, source_id=-1))
    U = pd.DataFrame(recs)
    gi = np.where(G["bm_idx"] >= 0)[0]
    for i in gi:
        j = G.at[i, "bm_idx"]
        U.at[j, "source_id"] = G.at[i, "source_id"]
        # membership: require both to agree if both available
        U.at[j, "mem"] = bool(U.at[j, "mem"]) and bool(G.at[i, "mem"])
        U.at[j, "bin_flag"] = bool(U.at[j, "bin_flag"]) or bool(G.at[i, "bin_flag"])
        if G.at[i, "ev"] < U.at[j, "ev"]:
            U.at[j, "v"], U.at[j, "ev"], U.at[j, "src"] = G.at[i, "v_zp"], G.at[i, "ev"], "G4"
    new = G[G["bm_idx"] < 0]
    U = pd.concat([U, pd.DataFrame(dict(ra=new.ra, dec=new.dec, v=new.v_zp, ev=new.ev, src="G4",
                                        mem=new.mem, bin_flag=new.bin_flag, G=new.phot_g_mean_mag,
                                        bp_rp=new.bp_rp, nrv=new.rv_nb_transits, source_id=new.source_id))],
                  ignore_index=True)
    U["mem"] = U["mem"].astype(bool)
    U["bin_flag"] = U["bin_flag"].astype(bool)
    g.add_cluster_frame(U, p, pm=False)
    U["v_rel"] = U["v"] - U["rv_persp"]      # relative to systemic, perspective removed
    g.save_csv(U, base + "_los.csv.gz", compression="gzip")
    g.save_csv(xm, base + "_los_xmatch.csv.gz", compression="gzip")
    summ = dict(n_gaia_rv=len(G), n_gaia_rv_mem=int(G["mem"].sum()),
                n_gaia_rv_mem_nobin=int((G["mem"] & ~G["bin_flag"]).sum()),
                n_gaia_bin_flag_mem=int((G["mem"] & G["bin_flag"]).sum()),
                n_gaia_nss_mem=int((G["mem"] & G["nss"]).sum()),
                n_bm=len(B), n_bm_mem=int(B["mem"].sum()), n_bm_mem_nobin=int((B["mem"] & ~B["bin_flag"]).sum()),
                n_bm_bin_mem=int((B["mem"] & B["bin_flag"]).sum()),
                n_xmatch=int((idx >= 0).sum()), n_xmatch_good=int(good.sum()),
                zp_G4_minus_BM_median=zp, zp_err=zp_err, zp_wmean=zp_wmean, z_scale=zscale,
                zbins=zbins.to_dict(orient="records"),
                n_union=len(U), n_union_mem=int(U["mem"].sum()), n_union_mem_nobin=int((U["mem"] & ~U["bin_flag"]).sum()),
                n_union_from_G4=int(((U["src"] == "G4") & U["mem"] & ~U["bin_flag"]).sum()),
                n_gaia_only_mem=int((new["mem"] & ~new["bin_flag"]).sum()))
    print(json.dumps(summ, indent=1, default=float))
    with open(base + "_los_summary.json", "w") as fh:
        json.dump(summ, fh, indent=1, default=float)


if __name__ == "__main__":
    run(sys.argv[1])
