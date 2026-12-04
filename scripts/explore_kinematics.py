"""Phase D.4: kinematic profiles and exploratory figures for one cluster.

Usage:  .venv/Scripts/python scripts/explore_kinematics.py NGC6752
Needs the outputs of prepare_gaia.py, prepare_los.py, prepare_hst.py (and, for 47 Tuc,
prepare_crowded.py).

Writes
  data/interim/<name>_prof_{gaia,hst,crowded,los}.csv   binned ML moments
  data/interim/<name>_rot_los.csv                        LOS rotation fits per radial bin
  data/interim/<name>_explore_summary.json
  figures/data/<name>/*.png
Every dispersion is a maximum-likelihood estimate with per-star errors deconvolved,
fitted together with a fixed field component and a free member fraction
(gcdata.fit_pm_bin / fit_los_bin). 1-sigma errors from the Hessian.
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
import gcdata as g  # noqa: E402

# reference categorical palette (dataviz skill, light mode), fixed order per dataset
C = dict(gaia="#257de0", hst="#f47230", los="#00b894", crowded="#6a4ce2", ref="#666666",
         field="#b8b8b8", alt="#ec4647")
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
                     "axes.edgecolor": "#888888", "legend.frameon": False, "savefig.dpi": 150,
                     "lines.linewidth": 1.5})


def scale_lines(ax, p, vertical=True):
    for k, lab, ls in (("rc", "$r_c$", ":"), ("rhl", "$r_h$", "--"), ("rt", "$r_t$", "-.")):
        ax.axvline(p[k + "_arcmin"], color="#999999", ls=ls, lw=1)
        ax.text(p[k + "_arcmin"], 1.0, " " + lab, transform=ax.get_xaxis_transform(), va="top",
                ha="left", fontsize=8, color="#555555")


def pm_profile(df, n_per_bin, rmin=None, rmax=None, min_members=60, mem_col="p_mem", edges=None):
    """Equal-member-number bins (members: p>0.5), or given edges; mixture fit on all
    stars in the bin (cluster Gaussian + fixed field likelihood, free member fraction)."""
    if edges is None:
        R_mem = df.loc[df[mem_col] > 0.5, "R"].values
        edges = g.equal_number_edges(R_mem, n_per_bin, rmin, rmax)
    rows = []
    for r0, r1 in zip(edges[:-1], edges[1:]):
        s = df[(df.R >= r0) & (df.R < r1)]
        nm = int((s[mem_col] > 0.5).sum())
        if nm < min_members:
            continue
        f = g.fit_pm_bin(s.muR.values, s.muT.values, s.cRR.values, s.cRT.values, s.cTT.values,
                         logLf=s.logLf.values, eta0=float(s[mem_col].mean()), w_init=s[mem_col].values)
        f.update(r0=r0, r1=r1, R=float(np.median(s.loc[s[mem_col] > 0.5, "R"])), n_mem=nm,
                 med_err=float(np.sqrt(np.median(s.loc[s[mem_col] > 0.5, "cRR"]))))
        rows.append(f)
    return pd.DataFrame(rows)


def los_profile(L, n_per_bin, s_out=40.0):
    if len(L) < 20:
        return pd.DataFrame(columns=["n", "eta", "mu", "s", "e_mu", "e_s", "r0", "r1", "R"])
    edges = g.equal_number_edges(L.R.values, n_per_bin)
    rows = []
    for r0, r1 in zip(edges[:-1], edges[1:]):
        s = L[(L.R >= r0) & (L.R < r1)]
        if len(s) < 20:
            continue
        f = g.fit_los_bin(s.v_rel.values, s.ev.values, v_out=0.0, s_out=s_out)
        f.update(r0=r0, r1=r1, R=float(np.median(s.R)))
        rows.append(f)
    return pd.DataFrame(rows)


def eb_split(ax, d, ycol, ecol, xscale=1.0, nmin=150, **kw):
    """errorbar; bins with fewer than nmin members drawn hollow (unreliable / contaminated)."""
    lab = kw.pop("label", None)
    good = d["n_mem"] >= nmin if "n_mem" in d else np.ones(len(d), bool)
    ax.errorbar(d.R[good] * xscale, d[ycol][good], d[ecol][good], label=lab, **kw)
    if (~good).any():
        ax.errorbar(d.R[~good] * xscale, d[ycol][~good], d[ecol][~good], mfc="white", **kw)


def load_rvdat(p):
    key = p["name"].replace("_", " ")
    rows = []
    with open(os.path.join(g.RAW, "baumgardt", "rv.dat")) as fh:
        for line in fh:
            if line.startswith(key + " ") and len(line.split()) >= 7:
                t = line.split()
                rows.append([float(t[2]), float(t[3]), float(t[4]), float(t[5]), t[6]])
    d = pd.DataFrame(rows, columns=["R_arcsec", "sig", "ep", "em", "src"])
    d["R"] = d.R_arcsec / 60
    return d


def load_vdisp(p):
    f = os.path.join(g.RAW, "hst_hacks", f"{p['hst_name']}_vdisp.txt")
    if not os.path.exists(f):
        return pd.DataFrame(columns=["bin", "n", "R_arcsec", "s", "es", "sR", "esR", "sT", "esT", "R"])
    d = pd.DataFrame(np.loadtxt(f, comments="#"),
                     columns=["bin", "n", "R_arcsec", "s", "es", "sR", "esR", "sT", "esT"])
    d["R"] = d.R_arcsec / 60
    return d


def main(name):
    p = g.cluster_params(name)
    gn = p["gaia_name"]
    base = os.path.join(g.INTERIM, gn)
    figd = os.path.join(g.FIGDIR, gn)
    os.makedirs(figd, exist_ok=True)
    kv = p["kms_per_masyr"]
    summ = dict(name=name, kms_per_masyr=kv)

    # ------------------------------------------------------------------ data
    G = pd.read_csv(base + "_gaia.csv.gz")
    K = G[G.pass_kin].copy()
    FS = pd.read_csv(base + "_gaia_fieldsample.csv.gz")
    L = pd.read_csv(base + "_los.csv.gz")
    Lm = L[L.mem & ~L.bin_flag].copy()
    has_hst = os.path.exists(base + "_hst.csv.gz")
    mlim = 19.0
    if has_hst:
        H = pd.read_csv(base + "_hst.csv.gz")
        mlim = json.load(open(base + "_hst_summary.json")).get("bright_limit_f606w", 19.0)
    else:   # no HACKS catalogue (omega Cen): empty frame with the needed columns
        H = pd.DataFrame({c: pd.Series(dtype=float) for c in
                          ["R", "x", "y", "muR", "muT", "cRR", "cRT", "cTT", "logLf", "m606"]})
        H["bright"] = pd.Series(dtype=bool)
        H["faint"] = pd.Series(dtype=bool)
    Hb = H[H.bright].copy()
    has_cf = os.path.exists(base + "_crowded.csv.gz")
    if has_cf:
        CF = pd.read_csv(base + "_crowded.csv.gz")
        CFk = CF[CF.pass_kin].copy()
    rvdat = load_rvdat(p)
    vd = load_vdisp(p)

    # ------------------------------------------------------------------ profiles
    nmem = int((K.p_mem > 0.5).sum())
    # inner part: equal-number bins; outskirts (R > 0.3 r_t, where the field dominates):
    # log-spaced bins out to the edge of the cone, kept if they hold >= 25 members
    r_sw = 0.3 * p["rt_arcmin"]
    prof_g = pm_profile(K, max(250, int((K.p_mem[K.R < r_sw] > 0.5).sum()) // 20), rmax=r_sw)
    eo = np.geomspace(r_sw, K.R.max() * 1.001, 6)
    prof_go = pm_profile(K, None, edges=eo, min_members=25)
    prof_g = pd.concat([prof_g, prof_go], ignore_index=True)
    summ["r_switch_arcmin"] = r_sw
    empty_pm = pd.DataFrame({c: pd.Series(dtype=float) for c in
                             ["R", "n", "n_mem", "eta", "mR", "mT", "sR", "sT", "e_mR", "e_mT", "e_sR",
                              "e_sT", "ratio", "e_ratio", "e_eta", "r0", "r1", "med_err"]})
    prof_h = pm_profile(Hb.assign(p_mem=1.0), max(300, len(Hb) // 12)) if len(Hb) >= 300 else empty_pm.copy()
    Hf = H[H.faint]
    prof_hf = pm_profile(Hf.assign(p_mem=1.0), max(300, len(Hf) // 12)) if len(Hf) >= 300 else empty_pm.copy()
    prof_l = los_profile(Lm, max(80, len(Lm) // 14))
    prof_lg = los_profile(Lm[Lm.src == "G4"], max(60, int((Lm.src == "G4").sum()) // 6))
    # Gaia crowding limit: radius outside which at least 25% of the G<19 PM members (p>0.5)
    # pass the astrometric quality cuts (unreliable_astrometry, RUWE, ...). Bins failing this
    # beyond 3 r_h (sparse outskirts) are ignored. 25% gives 4.2' (47 Tuc) and 2.3' (NGC 6752),
    # slightly more conservative than the 3' / 1.5' adopted by hand in docs/DATA.md.
    sel = (G.p_mem > 0.5) & (G.phot_g_mean_mag < 19)
    eb = np.geomspace(0.1, max(G.R.max(), 1.0), 40)
    na, _ = np.histogram(G.R[sel], eb)
    nk, _ = np.histogram(G.R[sel & G.pass_astrom], eb)
    frac = np.where(na >= 10, nk / np.maximum(na, 1), np.nan)
    PASS_MIN = 0.25
    ok = np.where(frac >= PASS_MIN)[0]
    bad = np.where(frac < PASS_MIN)[0]
    bad = bad[eb[bad] < 3 * p["rhl_arcmin"]]
    r_gmin = float(eb[bad[-1] + 1]) if len(bad) else (float(eb[ok[0]]) if len(ok) else np.nan)
    summ["R_gaia_min_arcmin"] = r_gmin
    summ["R_gaia_min_rh"] = r_gmin / p["rhl_arcmin"]
    summ["gaia_pass_fraction"] = dict(R=np.sqrt(eb[1:] * eb[:-1]).round(3).tolist(),
                                      frac=[None if not np.isfinite(v) else round(float(v), 3) for v in frac])
    print(f"Gaia crowding limit R_gaia_min = {r_gmin:.2f}' = {r_gmin / p['rhl_arcmin']:.2f} r_h")
    prof_g["reliable"] = prof_g.R >= r_gmin
    profs = dict(gaia=prof_g, hst=prof_h, hst_faint=prof_hf, los=prof_l, los_g4only=prof_lg)
    if has_cf:
        rmax_cf = 4.0   # beyond ~4' gaia_source is far more precise
        prof_c = pm_profile(CFk, max(250, int((CFk.p_mem > 0.5).sum()) // 15), rmax=rmax_cf)
        profs["crowded"] = prof_c
    for k, d in profs.items():
        for c in ("sR", "e_sR", "sT", "e_sT", "mR", "e_mR", "mT", "e_mT", "med_err"):
            if c in d:
                d[c + "_kms"] = d[c] * kv
        if "R" in d:
            d["R_rh"] = d["R"] / p["rhl_arcmin"]
            d["R_arcsec"] = d["R"] * 60
        g.save_csv(d, f"{base}_prof_{k}.csv")
        print(f"--- {k} ---")
        cols = [c for c in ("R", "n", "n_mem", "eta", "sR_kms", "e_sR_kms", "sT_kms", "e_sT_kms", "ratio",
                            "e_ratio", "mT_kms", "e_mT_kms", "mu", "s", "e_s") if c in d]
        print(d[cols].round(3).to_string(index=False))

    # ------------------------------------------------------------------ LOS rotation
    rot_edges = [0, p["rhl_arcmin"], 2 * p["rhl_arcmin"], 5 * p["rhl_arcmin"], 1e3]
    rot_rows = []
    for r0, r1 in zip(rot_edges[:-1], rot_edges[1:]):
        s = Lm[(Lm.R >= r0) & (Lm.R < r1)]
        if len(s) < 30:
            continue
        f = g.fit_los_rotation(s.v_rel.values, s.ev.values, s.PA.values, v_out=0.0, s_out=40.0)
        f.update(r0=r0, r1=r1, R=float(np.median(s.R)))
        rot_rows.append(f)
    rot = pd.DataFrame(rot_rows, columns=["n", "v0", "e_v0", "A", "e_A", "PA0", "e_PA0", "s", "e_s",
                                          "r0", "r1", "R"])
    fall = g.fit_los_rotation(Lm.v_rel.values, Lm.ev.values, Lm.PA.values, v_out=0.0, s_out=40.0)
    # without the perspective correction, for comparison
    fraw = g.fit_los_rotation((Lm.v - p["rv0"]).values, Lm.ev.values, Lm.PA.values, v_out=0.0, s_out=40.0)
    print("LOS rotation per bin:\n", rot.round(3).to_string(index=False))
    print("LOS rotation all:", {k: round(v, 3) for k, v in fall.items()})
    print("LOS rotation all, no perspective correction:", {k: round(v, 3) for k, v in fraw.items()})
    g.save_csv(rot, base + "_rot_los.csv")
    summ["los_rotation_all"] = fall
    summ["los_rotation_all_noperspective"] = fraw

    # PM rotation: PA of the PM rotation axis from a global fit of muT vs PA is not needed
    # for a spherical-ish system; record weighted mean muT inside / outside r_h
    def wmean(d, a, b):
        s = d[(d.R >= a) & (d.R < b)]
        if not len(s):
            return np.nan, np.nan
        w = 1 / s.e_mT ** 2
        return float(np.sum(w * s.mT) / w.sum() * kv), float(1 / np.sqrt(w.sum()) * kv)
    summ["gaia_mean_vT_kms"] = {f"{a:.1f}-{b:.1f}": wmean(prof_g, a, b) for a, b in
                                ((0, p["rhl_arcmin"]), (p["rhl_arcmin"], 3 * p["rhl_arcmin"]),
                                 (3 * p["rhl_arcmin"], 1e3))}

    # ------------------------------------------------------------------ counts
    summ["n_gaia_kin"] = len(K)
    summ["n_gaia_mem_p05"] = nmem
    summ["n_gaia_mem_beyond_rt"] = int(((K.p_mem > 0.5) & (K.R > p["rt_arcmin"])).sum())
    summ["n_gaia_mem_beyond_rt_sump"] = float(K.loc[K.R > p["rt_arcmin"], "p_mem"].sum())
    summ["n_los_mem_nobin"] = len(Lm)
    summ["n_hst_bright"] = len(Hb)
    summ["n_hst_faint"] = int(H.faint.sum())
    summ["has_hst"] = has_hst
    if has_hst:
        hs = json.load(open(base + "_hst_summary.json"))
        summ["hst_R_max_arcmin"] = hs["R_max_arcmin"]
        summ["gaia_hst_z_scale"] = hs["z_scale_all"]
        summ["n_gaia_hst_good"] = hs["n_gaia_match_good"]
    # mass-segregation proxy: faint/bright HST 1D dispersion ratio over the common radii
    if len(prof_h) and len(prof_hf):
        sb = np.sqrt(0.5 * (prof_h.sR ** 2 + prof_h.sT ** 2))
        sf = np.interp(prof_h.R, prof_hf.R, np.sqrt(0.5 * (prof_hf.sR ** 2 + prof_hf.sT ** 2)))
        inside = (prof_h.R >= prof_hf.R.min()) & (prof_h.R <= prof_hf.R.max())
        rr = (sf / sb)[inside]
        er = (np.sqrt(0.5) * np.hypot(prof_h.e_sR, prof_h.e_sT) / sb)[inside]
        # the error assumes faint and bright errors are similar; the bins are correlated
        # through the interpolation, so the error is approximate
        summ["hst_faint_over_bright"] = [float(np.sum(rr / er ** 2) / np.sum(1 / er ** 2)),
                                         float(np.sqrt(2.0 / np.sum(1 / er ** 2)))]
    # ellipticity of the member distribution (p_mem-weighted shape tensor of unit position
    # vectors) in an annulus outside the Gaia crowding limit. Qualitative only: diluted by
    # residual field stars and by any azimuthal incompleteness.
    a0 = max(r_gmin, p["rhl_arcmin"])
    a1 = min(a0 + 4 * p["rhl_arcmin"], 0.5 * p["rt_arcmin"])
    s = K[(K.R >= a0) & (K.R < a1)]
    w = s.p_mem.values
    if w.sum() > 100:
        xx, yy = s.x.values * 60, s.y.values * 60
        R2 = xx * xx + yy * yy
        ux, uy, uxy = xx * xx / R2, yy * yy / R2, xx * yy / R2

        def distortion(i):
            Qxx, Qyy, Qxy = np.sum(w[i] * ux[i]), np.sum(w[i] * uy[i]), np.sum(w[i] * uxy[i])
            return np.hypot(Qxx - Qyy, 2 * Qxy) / (Qxx + Qyy), Qxx, Qyy, Qxy
        e2, Qxx, Qyy, Qxy = distortion(np.arange(len(w)))
        # for a projected ellipse with axis ratio q and a power-law profile, <cos 2phi> = (1-q)/(1+q)
        # to first order in (1-q); so eps = 1 - q ~ 2 e2 / (1 + e2)
        eps = 2 * e2 / (1 + e2)
        pa_major = (0.5 * np.degrees(np.arctan2(2 * Qxy, Qyy - Qxx))) % 180   # from north through east
        rng = np.random.default_rng(1)
        boot = [distortion(rng.integers(0, len(w), len(w)))[0] for _ in range(200)]
        # bias of |e2| for a round cluster ~ sqrt(pi)/2 * sigma
        summ["ellipticity"] = dict(R_range_arcmin=[a0, a1], eps=float(eps), distortion=float(e2),
                                   e_distortion=float(np.std(boot)), PA_major=float(pa_major),
                                   n_eff=float(w.sum()))
    if has_cf:
        summ["n_crowded_kin"] = len(CFk)
        summ["n_crowded_mem"] = int((CFk.p_mem > 0.5).sum())

    # ================================================================== FIGURES
    title = p["display"]
    mem = K[K.p_mem > 0.5]

    # 1. sky map ------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(6.2, 6))
    ax.scatter(FS.x * 60, FS.y * 60, s=1, c=C["field"], lw=0, label="field (subsample)", rasterized=True)
    ax.scatter(mem.x * 60, mem.y * 60, s=1.5, c=C["gaia"], lw=0, label="Gaia members (p>0.5)",
               rasterized=True, zorder=2)
    ax.scatter(Lm.x * 60, Lm.y * 60, s=4, facecolor="none", edgecolor=C["los"], lw=0.4,
               label="LOS members", rasterized=True, zorder=1)
    t = np.linspace(0, 2 * np.pi, 300)
    for k, ls in (("rhl", "--"), ("rt", "-.")):
        r = p[k + "_arcmin"]
        ax.plot(r * np.cos(t), r * np.sin(t), color="#444444", ls=ls, lw=1)
    ax.set_aspect("equal")
    ax.invert_xaxis()
    ax.set_xlabel("x [arcmin]  (east to the left)")
    ax.set_ylabel("y [arcmin]  (north up)")
    ax.set_title(f"{title}: Gaia DR4 kinematic sample (G<19)\n"
                 "dashed circle $r_h$, dash-dot circle $r_t$")
    ax.legend(loc="upper right", markerscale=4, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "sky_map.png"))
    plt.close(fig)

    # 2. VPD ------------------------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(11, 5))
    for ax, lim in zip(axs, (12, 2.0)):
        ax.scatter(FS.mux, FS.muy, s=1, c=C["field"], lw=0, rasterized=True, label="field (subsample)")
        ax.scatter(mem.mux, mem.muy, s=1.5, c=C["gaia"], lw=0, rasterized=True, label="members (p>0.5)")
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        ax.set_xlabel(r"$\mu_x - \mu_{x,0}$ [mas/yr]")
        ax.set_ylabel(r"$\mu_y - \mu_{y,0}$ [mas/yr]")
    axs[0].legend(markerscale=5, fontsize=8, loc="lower left")
    axs[0].set_title(f"{title}: vector-point diagram (perspective-corrected)")
    axs[1].set_title("zoom on the cluster")
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "vpd.png"))
    plt.close(fig)

    # 3. CMD ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(5.5, 6.5))
    ax.scatter(FS.bp_rp, FS.phot_g_mean_mag, s=1, c=C["field"], lw=0, rasterized=True, label="field")
    sc = ax.scatter(K.bp_rp[K.p_mem > 0.1], K.phot_g_mean_mag[K.p_mem > 0.1], s=1.5,
                    c=K.p_mem[K.p_mem > 0.1], cmap="Blues", vmin=0, vmax=1, lw=0, rasterized=True)
    ax.scatter(Lm.bp_rp, Lm.G, s=6, facecolor="none", edgecolor=C["los"], lw=0.6, label="LOS members")
    ax.invert_yaxis()
    ax.set_xlim(-0.2, 2.5)
    ax.set_xlabel("BP - RP"); ax.set_ylabel("G")
    ax.set_title(f"{title}: CMD (colour = membership prob.)")
    fig.colorbar(sc, ax=ax, label="p_mem", shrink=0.7)
    ax.legend(markerscale=4, fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "cmd.png"))
    plt.close(fig)

    # 4. dispersion profiles ---------------------------------------------------
    fig, axs = plt.subplots(3, 1, figsize=(7.5, 10), sharex=True)
    ax = axs[0]
    ax.errorbar(prof_l.R, prof_l.s, prof_l.e_s, fmt="o", ms=5, color=C["los"], label="LOS: Baumgardt + Gaia DR4 (ML)")
    if len(prof_lg):
        ax.errorbar(prof_lg.R * 1.03, prof_lg.s, prof_lg.e_s, fmt="s", ms=4, mfc="none", color=C["los"],
                    alpha=0.7, label="LOS: Gaia-DR4-only stars")
    r = rvdat[rvdat.src == "RV"]
    ax.errorbar(r.R, r.sig, [r.em, r.ep], fmt="_", ms=8, color=C["ref"], alpha=0.8, label="Baumgardt rv.dat (RV)")
    ax.set_ylabel(r"$\sigma_{\rm los}$ [km/s]")
    ax.legend(fontsize=8)
    ax.set_title(f"{title}: velocity-dispersion profiles (D = {p['D']} kpc)")
    for ax, comp, lab in ((axs[1], "sR", r"$\sigma_{{\rm pm},R}$"), (axs[2], "sT", r"$\sigma_{{\rm pm},T}$")):
        eb_split(ax, prof_g, comp + "_kms", "e_" + comp + "_kms", fmt="o", ms=5,
                 color=C["gaia"], label="Gaia DR4 (G<19; hollow: <150 members)")
        ax.errorbar(prof_h.R, prof_h[comp + "_kms"], prof_h["e_" + comp + "_kms"], fmt="D", ms=4,
                    color=C["hst"], label=f"HST HACKS (F606W<{mlim:g})")
        if has_cf and len(prof_c):
            ax.errorbar(prof_c.R, prof_c[comp + "_kms"], prof_c["e_" + comp + "_kms"], fmt="^", ms=5,
                        color=C["crowded"], label="Gaia DR4 crowded field")
        ax.errorbar(vd.R, vd[comp] * kv, vd["e" + comp] * kv, fmt="_", color=C["ref"], alpha=0.8,
                    label="Libralato+22 vdisp.txt")
        v = rvdat[rvdat.src == "VB21"]
        ax.errorbar(v.R, v.sig, [v.em, v.ep], fmt="x", ms=4, color=C["ref"], alpha=0.6,
                    label="rv.dat VB21 (Gaia EDR3, 1D)")
        ax.set_ylabel(lab + " [km/s]")
        ax.legend(fontsize=8)
    for ax in axs:
        ax.set_xscale("log")
        scale_lines(ax, p)
        ax.set_ylim(bottom=0)
    axs[-1].set_xlabel("projected radius R [arcmin]")
    sec = axs[0].secondary_xaxis("top", functions=(lambda x: x * p["pc_per_arcmin"], lambda x: x / p["pc_per_arcmin"]))
    sec.set_xlabel("R [pc]")
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "dispersion_profiles.png"))
    plt.close(fig)

    # 5. anisotropy proxy -------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.axhline(1, color="#444444", lw=1)
    eb_split(ax, prof_g, "ratio", "e_ratio", fmt="o", ms=5, color=C["gaia"], label="Gaia DR4 (hollow: <150 members)")
    ax.errorbar(prof_h.R, prof_h.ratio, prof_h.e_ratio, fmt="D", ms=4, color=C["hst"], label=f"HST (F606W<{mlim:g})")
    ax.errorbar(prof_hf.R * 1.02, prof_hf.ratio, prof_hf.e_ratio, fmt="D", ms=4, mfc="none", color=C["hst"],
                alpha=0.7, label=f"HST ({mlim:g}<F606W<{mlim + 2:g})")
    if has_cf and len(prof_c):
        ax.errorbar(prof_c.R, prof_c.ratio, prof_c.e_ratio, fmt="^", ms=5, color=C["crowded"],
                    label="Gaia DR4 crowded field")
    rv_ = vd.sT / vd.sR
    erv = rv_ * np.hypot(vd.esT / vd.sT, vd.esR / vd.sR)
    ax.errorbar(vd.R, rv_, erv, fmt="_", color=C["ref"], alpha=0.8, label="Libralato+22 vdisp.txt")
    ax.set_xscale("log")
    scale_lines(ax, p)
    ax.set_ylim(0.5, 1.4)
    ax.set_xlabel("projected radius R [arcmin]")
    ax.set_ylabel(r"$\sigma_{{\rm pm},T}/\sigma_{{\rm pm},R}$")
    ax.set_title(f"{title}: anisotropy proxy (<1: radial bias, >1: tangential)")
    ax.legend(fontsize=8, ncol=2, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "anisotropy_proxy.png"))
    plt.close(fig)

    # 6. rotation -----------------------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    ax = axs[0]
    ax.axhline(0, color="#444444", lw=1)
    eb_split(ax, prof_g, "mT_kms", "e_mT_kms", fmt="o", ms=5, color=C["gaia"],
             label=r"Gaia DR4 mean $v_T$ (plane of sky)")
    ax.errorbar(prof_g.R * 1.03, prof_g.mR_kms, prof_g.e_mR_kms, fmt="o", ms=4, mfc="none",
                color=C["gaia"], alpha=0.6, label=r"Gaia DR4 mean $v_R$ (should be ~0)")
    if has_cf and len(prof_c):
        ax.errorbar(prof_c.R, prof_c.mT_kms, prof_c.e_mT_kms, fmt="^", ms=5, color=C["crowded"],
                    label=r"crowded field mean $v_T$")
    if len(rot):
        ax.errorbar(rot.R, rot.A, rot.e_A, fmt="s", ms=6, color=C["los"],
                    label=r"LOS rotation amplitude $A$ (sinusoid fit)")
    ax.set_xscale("log")
    scale_lines(ax, p)
    ax.set_xlabel("projected radius R [arcmin]")
    ax.set_ylabel("km/s")
    ax.set_title(r"rotation: $v_T>0$ = counter-clockwise in (x=E, y=N)")
    ax.legend(fontsize=8)
    ax = axs[1]
    ax.scatter(Lm.PA, Lm.v_rel, s=3, c=C["field"], lw=0, label="LOS members", rasterized=True)
    pb = np.arange(0, 361, 30)
    mids, mv, ev_ = [], [], []
    for a, b in zip(pb[:-1], pb[1:]):
        s = Lm[(Lm.PA >= a) & (Lm.PA < b)]
        if len(s) > 10:
            f = g.fit_los_bin(s.v_rel.values, s.ev.values, v_out=0.0, s_out=40.0)
            mids.append(0.5 * (a + b)); mv.append(f["mu"]); ev_.append(f["e_mu"])
    ax.errorbar(mids, mv, ev_, fmt="o", color=C["los"], ms=6, label="ML mean per 30° sector")
    pa = np.linspace(0, 360, 361)
    ax.plot(pa, fall["v0"] + fall["A"] * np.sin(np.deg2rad(pa - fall["PA0"])), color=C["los"],
            label=f"fit: A={fall['A']:.2f}±{fall['e_A']:.2f} km/s, PA0={fall['PA0']:.0f}°")
    ax.plot(pa, fraw["v0"] + fraw["A"] * np.sin(np.deg2rad(pa - fraw["PA0"])), color=C["alt"], ls="--",
            label=f"no perspective corr.: A={fraw['A']:.2f}")
    ax.set_ylim(-4 * fall["s"], 4 * fall["s"])
    ax.set_xlim(0, 360)
    ax.set_xlabel("position angle PA [deg, N through E]")
    ax.set_ylabel(r"$v_{\rm los} - v_{\rm sys,persp}$ [km/s]")
    ax.set_title("LOS velocity vs position angle (all radii)")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "rotation.png"))
    plt.close(fig)

    # 7. surface number density --------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    e = np.logspace(np.log10(0.1), np.log10(K.R.max()), 30)
    area = np.pi * (e[1:] ** 2 - e[:-1] ** 2)
    Rm = np.sqrt(e[1:] * e[:-1])
    for d, col, lab, wcol in ((K, C["gaia"], "Gaia DR4 G<19, Σ p_mem", "p_mem"),
                              (Hb, C["hst"], "HST F606W<19 (quality sample)", None),
                              (Lm, C["los"], "LOS members", None)) + (((CFk, C["crowded"], "crowded field, Σ p_mem", "p_mem"),) if has_cf else ()):
        w = d[wcol].values if wcol else np.ones(len(d))
        n, _ = np.histogram(d.R.values, e, weights=w)
        n2, _ = np.histogram(d.R.values, e, weights=w ** 2)
        ok = n >= 1
        ax.errorbar(Rm[ok], n[ok] / area[ok], np.sqrt(n2[ok]) / area[ok], fmt="o-", ms=3, color=col, label=lab)
    # field level: sum over all non-member kinematic stars per area
    fl = (1 - K.p_mem).sum() / (np.pi * K.R.max() ** 2)
    ax.axhline(fl, color=C["field"], ls=":", label="field density (G<19, plx+quality cuts)")
    ax.set_xscale("log"); ax.set_yscale("log")
    scale_lines(ax, p)
    ax.set_xlabel("projected radius R [arcmin]")
    ax.set_ylabel(r"members per arcmin$^2$")
    ax.set_title(f"{title}: member surface density (NOT completeness-corrected)")
    ax.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "surface_density.png"))
    plt.close(fig)

    # 8. diagnostics: LOS zero point, Gaia-HST, Gaia sigma vs magnitude --------------
    xm = pd.read_csv(base + "_los_xmatch.csv.gz")
    gx = xm[xm.mem & xm.bm_mem & ~xm.bin_flag & ~xm.bm_bin_flag]
    if os.path.exists(base + "_hst_gaia_xmatch.csv.gz"):
        hx = pd.read_csv(base + "_hst_gaia_xmatch.csv.gz")
    else:
        hx = pd.DataFrame(columns=["h_pass_q", "p_mem", "phot_g_mean_mag", "pass_astrom", "dpmra",
                                   "pmra_error", "h_pmra_error", "R"])
    hx = hx[hx.h_pass_q.astype(bool) & (hx.p_mem > 0.9) & (hx.phot_g_mean_mag < 19)]
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.5))
    ax = axs[0]
    ax.errorbar(gx.grvs_mag, gx.dv, gx.edv, fmt="o", ms=2, color=C["los"], alpha=0.5, lw=0.5)
    ax.axhline(0, color="#444444", lw=1)
    ax.set_ylim(-15, 15)
    ax.set_xlabel("G_RVS"); ax.set_ylabel(r"$v_{\rm DR4} - v_{\rm Baumgardt}$ [km/s]")
    ax.set_title("LOS zero point (members, non-binaries)")
    ax = axs[1]
    for sel, lab, col in ((hx.pass_astrom.astype(bool), "Gaia passes quality cuts", C["gaia"]),
                          (~hx.pass_astrom.astype(bool), "Gaia fails quality cuts", C["alt"])):
        s = hx[sel]
        z = (s.dpmra - s.dpmra.median()) / np.hypot(s.pmra_error, s.h_pmra_error)
        eb = np.array([0, 0.5, 1, 1.5, 2, 2.5, 3.5])
        Rm_, zs = [], []
        for a, b in zip(eb[:-1], eb[1:]):
            zz = z[(s.R >= a) & (s.R < b)]
            if len(zz) > 15:
                Rm_.append(0.5 * (a + b)); zs.append(1.4826 * np.median(np.abs(zz - np.median(zz))))
        ax.plot(Rm_, zs, "o-", color=col, label=lab)
    ax.axhline(1, color="#444444", lw=1)
    ax.set_xlabel("R [arcmin]"); ax.set_ylabel("robust std of normalised PM difference")
    ax.set_title("Gaia DR4 vs HST: error-scale test (RA comp.)")
    ax.legend(fontsize=8)
    ax = axs[2]
    redges = [p["rhl_arcmin"] * f for f in (1, 2, 4, 8)]
    for (a, b), mk in zip(zip(redges[:-1], redges[1:]), ("o", "s", "D")):
        xs, ys, es = [], [], []
        for g0, g1 in ((10, 17), (17, 18), (18, 19)):
            s = K[(K.R >= a) & (K.R < b) & (K.phot_g_mean_mag >= g0) & (K.phot_g_mean_mag < g1)]
            if len(s) < 50:
                continue
            f = g.fit_pm_bin(s.muR.values, s.muT.values, s.cRR.values, s.cRT.values, s.cTT.values, logLf=s.logLf.values)
            sig = np.sqrt(0.5 * (f["sR"] ** 2 + f["sT"] ** 2)) * kv
            xs.append(0.5 * (g0 + g1)); ys.append(sig); es.append(0.5 * np.hypot(f["e_sR"], f["e_sT"]) * kv)
        ax.errorbar(xs, ys, es, fmt=mk + "-", color=C["gaia"], label=f"R = {a:.1f}-{b:.1f}'")
    ax.set_xlabel("G (bin centre)"); ax.set_ylabel(r"$\sigma_{\rm pm}$ (1D) [km/s]")
    ax.set_title("Gaia: dispersion vs magnitude (flat if errors OK)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(figd, "diagnostics.png"))
    plt.close(fig)

    with open(base + "_explore_summary.json", "w") as fh:
        json.dump(summ, fh, indent=1, default=float)
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main(sys.argv[1])
