"""Qualitative comparative kinematic survey of the clusters processed by run_phase_d.py.

Usage:  .venv/Scripts/python scripts/survey_compare.py [NGC104 NGC6752 ...]   (default: gcdata.SURVEY)
        .venv/Scripts/python scripts/survey_compare.py --all --out figures/survey_ext   (extended sample)

Reads data/interim/<name>_prof_*.csv, *_rot_los.csv and *_summary.json, and writes
  figures/survey/a_anisotropy.png         sigma_T/sigma_R vs R/r_h (HST + Gaia), small multiples
  figures/survey/a_anisotropy_overlay.png all clusters overlaid, grouped by concentration
  figures/survey/b_sigma_norm.png         sigma/sigma_0 vs R/r_h (PM 1D and LOS) + isotropic King
  figures/survey/c_rotation.png           v_T/sigma_0 (Gaia PM) and LOS amplitude A/sigma_0
  figures/survey/d_outer.png              outer sigma vs R/r_t, King and Keplerian references
  figures/survey/d_outer_slopes.png       outer log-slope, data vs King
  figures/survey/e_central.png            innermost HST bins in arcsec, r_infl of a 0.5% BH
  figures/survey/survey_table.csv / .json numbers used in docs/SURVEY.md
No model fitting: the King curves are isotropic lowered-isothermal (gcdf, Mode II) models
with W0 chosen so that log10(r_t/R_c) matches the catalogue concentration.
"""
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
sys.path.insert(0, os.path.dirname(HERE))
import gcdata as g  # noqa: E402

OUT = os.path.join(g.ROOT, "figures", "survey")
C = dict(gaia="#257de0", hst="#f47230", los="#00b894", ref="#666666", king="#444444", tot="#6a4ce2")
GROUP_C = {"core-collapsed": "#ec4647", "concentrated": "#6a4ce2", "extended core": "#257de0"}
G_PC = 4.30091e-3   # pc (km/s)^2 / Msun
# core-collapsed in Harris (1996, 2010 edition), 'c' flag on the concentration
CORE_COLLAPSED = {"NGC_6397", "NGC_6752", "NGC_7099", "NGC_7078"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
                     "axes.edgecolor": "#888888", "legend.frameon": False, "savefig.dpi": 150,
                     "lines.linewidth": 1.5})


# ---------------------------------------------------------------- King references
_KING = {}


def king_grid():
    """Isotropic King models for W0 = 2 to 15, with concentration, radii and normalised projected
    dispersions; computed once and remembered.
    """
    if _KING:
        return _KING
    from gcdf.df import f1_lowered_isothermal, h_isotropic
    from gcdf.selfconsistent import solve_mode2
    for W0 in np.arange(2.0, 15.01, 0.5):
        m = solve_mode2(f1_lowered_isothermal(1), h_isotropic(), float(W0))
        R = np.geomspace(1e-3, 0.999 * m.r_t, 300)
        pr = m.project(R)
        S = pr["Sigma"]
        Rc = float(np.interp(0.5, (S / S[0])[::-1], R[::-1]))
        cum = np.cumsum(2 * np.pi * R * S * np.gradient(R))
        Rh = float(np.interp(0.5 * cum[-1], cum, R))
        s0 = pr["sig_los"][0]
        _KING[float(W0)] = dict(W0=float(W0), c=np.log10(m.r_t / Rc), Rh=Rh, rt=m.r_t, R=R,
                                los=pr["sig_los"] / s0,
                                pm=np.sqrt(0.5 * (pr["sig_pmR"] ** 2 + pr["sig_pmT"] ** 2)) / s0)
    return _KING


def king_for(p):
    """(King model whose concentration log10(r_t / R_c) is closest to the catalogue value, that value)."""
    c = np.log10(p["rt_pc"] / p["rc_pc"])
    grid = king_grid()
    k = min(grid.values(), key=lambda m: abs(m["c"] - c))
    return k, c


# ---------------------------------------------------------------- loading
def load(name):
    """Read all profiles of one cluster and prepare them: radii in units of r_h, reliability and range
    flags, and the cluster's concentration group.
    """
    p = g.cluster_params(name)
    base = os.path.join(g.INTERIM, p["gaia_name"])
    rd = lambda k: pd.read_csv(f"{base}_prof_{k}.csv") if os.path.exists(f"{base}_prof_{k}.csv") else pd.DataFrame()
    d = dict(p=p, summ=json.load(open(base + "_explore_summary.json")),
             gaia=rd("gaia"), hst=rd("hst"), hst_faint=rd("hst_faint"), los=rd("los"),
             rot=pd.read_csv(base + "_rot_los.csv") if os.path.exists(base + "_rot_los.csv") else pd.DataFrame())
    rh = p["rhl_arcmin"]
    for k in ("gaia", "hst", "hst_faint", "los", "rot"):
        df = d[k]
        if len(df) and "R" in df:
            df["R_rh"] = df["R"] / rh
    gp = d["gaia"]
    rmin = d["summ"].get("R_gaia_min_arcmin", 0.0)
    if len(gp):
        gp["reliable"] = gp.R >= rmin
        # bins beyond 0.6 r_t (Jacobi radius) are dropped: counts collapse and the field dominates
        inside = gp.R < 0.6 * p["rt_arcmin"]
        # failed-fit guard (added for the extended sample): in a field-dominated outer bin the
        # "cluster" Gaussian can capture field stars (NGC 2808 at 31', member fraction 1%,
        # sigma = 34 km/s). Drop bins whose 1D sigma exceeds 1.5 sigma_0; no bin of the
        # original 15 clusters is affected.
        sane = np.sqrt(0.5 * (gp.sR_kms ** 2 + gp.sT_kms ** 2)) <= 1.5 * p["sig0"]
        gp["good"] = gp.reliable & (gp.n_mem >= 150) & inside & sane
        gp["ok"] = gp.reliable & (gp.n_mem >= 25) & inside & sane
        # total tangential second moment ratio sqrt(sigma_T^2 + <v_T>^2)/sigma_R (rotation included)
        tt = np.sqrt(gp.sT ** 2 + gp.mT ** 2)
        gp["tot"] = tt / gp.sR
        e_tt = np.sqrt((gp.sT * gp.e_sT) ** 2 + (gp.mT * gp.e_mT) ** 2) / tt
        gp["e_tot"] = gp.tot * np.hypot(e_tt / tt, gp.e_sR / gp.sR)
    for k in ("gaia", "hst", "hst_faint"):
        df = d[k]
        if len(df):
            df["s1d"] = np.sqrt(0.5 * (df.sR_kms ** 2 + df.sT_kms ** 2))
            df["e_s1d"] = np.sqrt((df.sR_kms * df.e_sR_kms) ** 2 + (df.sT_kms * df.e_sT_kms) ** 2) / (2 * df.s1d)
    d["group"] = ("core-collapsed" if p["name"] in CORE_COLLAPSED else
                  "concentrated" if np.log10(p["rt_pc"] / p["rc_pc"]) >= 1.85 else "extended core")
    return d


def inner_hst(d, n_per_bin=120):
    """Fine HST bins near the centre (bright tracer): ~120 stars per bin out to the radius of
    the second standard HST bin. Same ML mixture fit as explore_kinematics.pm_profile."""
    p = d["p"]
    f = os.path.join(g.INTERIM, f"{p['gaia_name']}_hst.csv.gz")
    if not os.path.exists(f) or len(d["hst"]) < 2:
        return pd.DataFrame()
    H = pd.read_csv(f, usecols=["R", "muR", "muT", "cRR", "cRT", "cTT", "logLf", "bright"])
    H = H[H.bright]
    rmax = float(d["hst"].R.values[1])
    s = H[H.R < rmax].sort_values("R")
    nb = max(len(s) // n_per_bin, 1)
    edges = np.quantile(s.R.values, np.linspace(0, 1, nb + 1))
    rows = []
    for r0, r1 in zip(edges[:-1], edges[1:]):
        b = s[(s.R >= r0) & (s.R <= r1)]
        if len(b) < 50:
            continue
        r = g.fit_pm_bin(b.muR.values, b.muT.values, b.cRR.values, b.cRT.values, b.cTT.values,
                         logLf=b.logLf.values, eta0=0.98)
        r.update(R=float(np.median(b.R)), r0=r0, r1=r1)
        rows.append(r)
    out = pd.DataFrame(rows)
    kv = p["kms_per_masyr"]
    for c in ("sR", "e_sR", "sT", "e_sT"):
        out[c + "_kms"] = out[c] * kv
    out["s1d"] = np.sqrt(0.5 * (out.sR_kms ** 2 + out.sT_kms ** 2))
    out["e_s1d"] = np.sqrt((out.sR_kms * out.e_sR_kms) ** 2 + (out.sT_kms * out.e_sT_kms) ** 2) / (2 * out.s1d)
    out["R_rh"] = out.R / p["rhl_arcmin"]
    out.to_csv(os.path.join(g.INTERIM, f"{p['gaia_name']}_prof_hst_inner.csv"), index=False, float_format="%.6g")
    return out


def wmean(v, e):
    """Error-weighted mean: (mean, error, reduced chi^2 of the scatter, number of points used)."""
    v, e = np.asarray(v, float), np.asarray(e, float)
    ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
    if ok.sum() == 0:
        return np.nan, np.nan, np.nan, 0
    w = 1 / e[ok] ** 2
    m = np.sum(w * v[ok]) / w.sum()
    chi2 = float(np.sum(w * (v[ok] - m) ** 2) / max(ok.sum() - 1, 1))
    return float(m), float(1 / np.sqrt(w.sum())), chi2, int(ok.sum())


def ratio_points(d):
    """Combined sigma_T/sigma_R: HST bright everywhere it exists, Gaia reliable bins outside."""
    rows = []
    h = d["hst"]
    for _, r in h.iterrows():
        # HST mean motions are not physical (plate transformations remove solid-body rotation):
        # no total tangential moment there
        rows.append(("hst", r.R, r.R_rh, r.ratio, r.e_ratio, True, np.nan, np.nan))
    gp = d["gaia"]
    for _, r in gp[gp.ok].iterrows():
        rows.append(("gaia", r.R, r.R_rh, r.ratio, r.e_ratio, bool(r.good), r.tot, r.e_tot))
    return pd.DataFrame(rows, columns=["src", "R", "R_rh", "ratio", "e_ratio", "good", "tot", "e_tot"])


def pm_pattern(d):
    """Per Gaia annulus: weighted least-squares fit of the mean muR and muT of members as
    a function of PA, m(PA) = a0 + a1 cos PA + b1 sin PA + a2 cos 2PA + b2 sin 2PA.
    Pure rotation gives a constant muT and muR = 0. Harmonics signal a non-tangential pattern
    (or a systemic-PM / perspective error: first harmonic in both components, 90 deg apart).
    Returns rows with harmonic amplitudes (km/s), Delta chi2 (4 dof) and the rms of the fitted
    pattern, which inflates a single-mean sigma by var_pattern."""
    from scipy.stats import chi2 as chi2d
    p = d["p"]
    gp = d["gaia"]
    f = os.path.join(g.INTERIM, f"{p['gaia_name']}_gaia.csv.gz")
    G = pd.read_csv(f, usecols=["R", "PA", "muR", "muT", "cRR", "cTT", "p_mem", "pass_kin"])
    G = G[G.pass_kin & (G.p_mem > 0.5)]
    kv = p["kms_per_masyr"]
    rows = []
    for _, b in gp[gp.ok].iterrows():
        s = G[(G.R >= b.r0) & (G.R < b.r1)]
        if len(s) < 50:
            continue
        pa = np.deg2rad(s.PA.values)
        X = np.c_[np.ones(len(s)), np.cos(pa), np.sin(pa), np.cos(2 * pa), np.sin(2 * pa)]
        r = dict(R_rh=b.R_rh, n=len(s))
        for comp, sig, cc in (("R", b.sR, "cRR"), ("T", b.sT, "cTT")):
            y = s["mu" + comp].values
            w = 1 / (sig ** 2 + s[cc].values)
            A = X.T @ (X * w[:, None])
            beta = np.linalg.solve(A, X.T @ (w * y))
            chi_full = np.sum(w * (y - X @ beta) ** 2)
            m0 = np.sum(w * y) / w.sum()
            chi_const = np.sum(w * (y - m0) ** 2)
            dchi = chi_const - chi_full
            r["A1_" + comp] = float(np.hypot(beta[1], beta[2]) * kv)
            r["A2_" + comp] = float(np.hypot(beta[3], beta[4]) * kv)
            r["dchi2_" + comp] = float(dchi)
            r["p_" + comp] = float(chi2d.sf(dchi, 4))
            r["rms_pattern_" + comp] = float(np.sqrt(0.5 * (beta[1] ** 2 + beta[2] ** 2 + beta[3] ** 2 + beta[4] ** 2)) * kv)
            r["sig_" + comp] = float(sig * kv)
        rows.append(r)
    return pd.DataFrame(rows)


def outer_slope(d, rmin_rh=2.0):
    """Slope d ln sigma / d ln R of the Gaia dispersion beyond rmin_rh half-light radii.

    Weighted straight-line fit; returns (slope, error, first radius, last radius), NaN for < 3 rings.
    """
    gp = d["gaia"]
    s = gp[gp.ok & (gp.R_rh >= rmin_rh)]
    if len(s) < 3:
        return np.nan, np.nan, np.nan, np.nan
    x, y = np.log(s.R.values), np.log(s.s1d.values)
    e = s.e_s1d.values / s.s1d.values
    w = 1 / e ** 2
    A = np.c_[np.ones_like(x), x]
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    b = cov @ (A.T @ (w * y))
    return float(b[1]), float(np.sqrt(cov[1, 1])), float(s.R_rh.min()), float(s.R_rh.max())


def stats(d):
    """All numbers of one cluster for the survey table.

    Anisotropy ratios in five ranges of R/r_h (about the mean, and with rotation included), peak
    rotation, v/sigma at r_h, inclination estimate, proper-motion patterns, outer slope against the King
    model, central rise of the dispersion, and the influence radius of a black hole of 0.5% of the mass.
    """
    p, summ = d["p"], d["summ"]
    s0 = p["sig0"]
    rh = p["rhl_arcmin"]
    out = dict(name=p["name"], display=p["display"], D_kpc=p["D"], mass=p["mass"], sig0=s0,
               rc_pc=p["rc_pc"], rh_pc=p["rhl_pc"], rt_pc=p["rt_pc"], rh_arcmin=rh,
               c=np.log10(p["rt_pc"] / p["rc_pc"]), rc_over_rh=p["rc_pc"] / p["rhl_pc"],
               core_collapsed=p["name"] in CORE_COLLAPSED, group=d["group"],
               n_gaia=summ.get("n_gaia_mem_p05"), n_hst=summ.get("n_hst_bright"),
               n_hst_faint=summ.get("n_hst_faint"), n_los=summ.get("n_los_mem_nobin"),
               R_gaia_min_arcmin=summ.get("R_gaia_min_arcmin"), R_gaia_min_rh=summ.get("R_gaia_min_rh"),
               hst_Rmax_rh=(summ.get("hst_R_max_arcmin", np.nan) / rh),
               gaia_hst_z=(np.mean(summ["gaia_hst_z_scale"]) if summ.get("n_gaia_hst_good", 0) >= 20
                           else np.nan),
               n_gaia_hst=summ.get("n_gaia_hst_good"),
               faint_over_bright=summ.get("hst_faint_over_bright", [np.nan, np.nan]),
               ellipticity=summ.get("ellipticity", {}))
    rp = ratio_points(d)
    for lab, a, b in (("r<0.5", 0, 0.5), ("0.5-1", 0.5, 1), ("1-3", 1, 3), ("3-8", 3, 8), (">8", 8, 1e9)):
        s = rp[(rp.R_rh >= a) & (rp.R_rh < b) & rp.good]
        out["ratio_" + lab] = wmean(s.ratio, s.e_ratio)
    # rotation: Gaia v_T (signed, km/s) and LOS amplitude
    gp = d["gaia"]
    g_ok = gp[gp.ok] if len(gp) else gp
    if len(g_ok):
        i = np.nanargmax(np.abs(g_ok.mT_kms.values))
        out["vT_peak"] = [float(g_ok.mT_kms.values[i]), float(g_ok.e_mT_kms.values[i]), float(g_ok.R_rh.values[i])]
        out["vT_mean_1_3rh"] = wmean(g_ok.mT_kms[(g_ok.R_rh >= 1) & (g_ok.R_rh < 3)],
                                     g_ok.e_mT_kms[(g_ok.R_rh >= 1) & (g_ok.R_rh < 3)])
        out["vR_mean"] = wmean(g_ok.mR_kms, g_ok.e_mR_kms)
    lr = summ.get("los_rotation_all", {})
    out["los_A_all"] = [lr.get("A", np.nan), lr.get("e_A", np.nan), lr.get("PA0", np.nan), lr.get("e_PA0", np.nan)]
    rot = d["rot"]
    if len(rot):
        i = int(np.nanargmax(rot.A.values / np.maximum(rot.e_A.values, 1e-3)))
        out["los_A_bins"] = rot[["R_rh", "A", "e_A", "PA0", "n"]].round(3).values.tolist()
    # total tangential moment ratio (Gaia only; rotation included)
    for lab, a, b in (("1-3", 1, 3), ("3-8", 3, 8), (">8", 8, 1e9)):
        s_ = rp[(rp.R_rh >= a) & (rp.R_rh < b) & rp.good & (rp.src == "gaia")]
        out["tot_" + lab] = wmean(s_.tot, s_.e_tot)
        out["gratio_" + lab] = wmean(s_.ratio, s_.e_ratio)
    # v_rot / sigma at r_h (Gaia v_T and 1D sigma, nearest reliable bin to r_h)
    if len(g_ok):
        j = int(np.argmin(np.abs(np.log(g_ok.R_rh.values))))
        rr = g_ok.iloc[j]
        out["vsig_rh"] = [float(abs(rr.mT_kms) / rr.s1d), float(rr.e_mT_kms / rr.s1d), float(rr.R_rh)]
    # inclination of the rotation axis from the line of sight: tan(i) ~ A_los / |v_T|, peaks
    # within the radial range of the LOS bins (crude: ignores the different projection weights)
    rot = d["rot"]
    if len(g_ok) and len(rot):
        A, eA = rot.A.values, rot.e_A.values
        k_ = int(np.argmax(A - eA))
        vt = np.abs(g_ok.mT_kms.values)
        jj = int(np.argmax(vt))
        Am, eAm, vtm, evt = A[k_], eA[k_], vt[jj], g_ok.e_mT_kms.values[jj]
        rng = np.random.default_rng(2)
        sim = np.degrees(np.arctan2(np.abs(Am + eAm * rng.standard_normal(4000)),
                                    np.abs(vtm + evt * rng.standard_normal(4000))))
        out["incl"] = dict(A=float(Am), e_A=float(eAm), vT=float(vtm), e_vT=float(evt),
                           i_deg=float(np.degrees(np.arctan2(Am, vtm))), i_lo=float(np.percentile(sim, 16)),
                           i_hi=float(np.percentile(sim, 84)),
                           significant=bool(Am > 3 * eAm or vtm > 3 * evt))
    # non-tangential PM pattern per annulus
    pat = d.get("pattern", pd.DataFrame())
    if len(pat):
        bad = pat[(pat.p_R < 1e-3) | (pat.p_T < 1e-3)]
        out["pattern_flags"] = bad[["R_rh", "n", "A1_R", "A2_R", "A1_T", "A2_T", "p_R", "p_T",
                                    "rms_pattern_T", "sig_T"]].round(4).values.tolist()
        out["pattern_max_rmsT_over_sigT"] = float((pat.rms_pattern_T / pat.sig_T).max())
    out["outer_slope"] = outer_slope(d)
    k, c = king_for(p)
    out["king_W0"] = k["W0"]
    lo, hi = out["outer_slope"][2], out["outer_slope"][3]
    if np.isfinite(lo):
        xr = k["R"] / k["Rh"]
        # King's own truncation radius is only ~9-13 R_h (smaller than the Jacobi r_t/r_h of
        # 16-65 in the catalogue), so restrict to R < 0.7 r_t(King) where the King slope is defined
        sel = (xr >= lo) & (xr <= min(hi, 0.7 * k["rt"] / k["Rh"]))
        if sel.sum() > 3:
            out["king_outer_slope"] = float(np.polyfit(np.log(xr[sel]), np.log(k["pm"][sel]), 1)[0])
    # outermost Gaia bins vs King (sigma/sigma0) at the same R/r_h
    if len(g_ok):
        last = g_ok.iloc[-1]
        out["outer_last"] = dict(R_rh=float(last.R_rh), R_rt=float(last.R / p["rt_arcmin"]),
                                 s_over_s0=float(last.s1d / s0), e=float(last.e_s1d / s0),
                                 king=float(np.interp(last.R_rh, k["R"] / k["Rh"], k["pm"])),
                                 ratio=float(last.ratio), e_ratio=float(last.e_ratio), n_mem=int(last.n_mem))
    # central behaviour: innermost HST bin vs the next two
    hi = d.get("hst_inner", pd.DataFrame())
    if len(hi) >= 3:
        # innermost fine bin vs the mean of the outer half of the fine bins
        k_, c_ = king_for(p)
        n2 = len(hi) // 2
        m2, e2, _, _ = wmean(hi.s1d.values[n2:], hi.e_s1d.values[n2:])
        kin = np.interp(hi.R_rh.values[0], k_["R"] / k_["Rh"], k_["pm"])
        kout = np.interp(np.median(hi.R_rh.values[n2:]), k_["R"] / k_["Rh"], k_["pm"])
        out["central_fine"] = dict(R_in_arcsec=float(hi.R.values[0] * 60), R_out_arcsec=float(np.median(hi.R.values[n2:]) * 60),
                                   s_in=float(hi.s1d.values[0]), e_in=float(hi.e_s1d.values[0]), s_out=m2, e_out=e2,
                                   ratio=float(hi.s1d.values[0] / m2),
                                   e_ratio=float(hi.s1d.values[0] / m2 * np.hypot(hi.e_s1d.values[0] / hi.s1d.values[0], e2 / m2)),
                                   king_ratio=float(kin / kout), n_bins=len(hi),
                                   aniso_in=float(hi.sT.values[0] / hi.sR.values[0]))
    h = d["hst"]
    if len(h) >= 3:
        s_in, e_in = h.s1d.values[0], h.e_s1d.values[0]
        m2, e2, _, _ = wmean(h.s1d.values[1:3], h.e_s1d.values[1:3])
        kin = np.interp(h.R_rh.values[0], k["R"] / k["Rh"], k["pm"])
        k23 = np.interp(np.mean(h.R_rh.values[1:3]), k["R"] / k["Rh"], k["pm"])
        out["central"] = dict(R_in_arcsec=float(h.R_arcsec.values[0] if "R_arcsec" in h else h.R.values[0] * 60),
                              R_23_arcsec=float(np.mean(h.R.values[1:3]) * 60),
                              s_in=float(s_in), e_in=float(e_in), s_23=float(m2), e_23=float(e2),
                              ratio=float(s_in / m2), e_ratio=float(s_in / m2 * np.hypot(e_in / s_in, e2 / m2)),
                              king_ratio=float(kin / k23), n_per_bin=int(h.n.values[0]),
                              med_err_over_sigma=float(h.med_err_kms.values[0] / s_in) if "med_err_kms" in h else np.nan)
    sig_c = h.s1d.values[0] if len(h) else s0
    mbh = 0.005 * p["mass"]
    r_infl_pc = G_PC * mbh / s0 ** 2
    out["r_infl_arcsec"] = r_infl_pc / p["pc_per_arcmin"] * 60
    out["r_infl_pc"] = r_infl_pc
    return out


# ---------------------------------------------------------------- figures
def grid(n, w=3.2, h=2.5):
    """Figure with five panels per row for n clusters, each w x h inches; unused panels hidden."""
    nc = 5
    nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(w * nc, h * nr), squeeze=False)
    for ax in axs.flat[n:]:
        ax.set_visible(False)
    return fig, list(axs.flat)


def n_used(axs):
    """Number of visible panels."""
    return sum(ax.get_visible() for ax in axs)


def mark_rh(ax, p, rgmin_rh=None, x="rh"):
    """Mark r_h (dashed), r_t (dash-dot) and the radii where Gaia is too crowded (grey) on an R/r_h axis."""
    ax.axvline(1, color="#999999", ls="--", lw=0.8)
    rt = p["rt_pc"] / p["rhl_pc"]
    ax.axvline(rt, color="#999999", ls="-.", lw=0.8)
    if rgmin_rh:
        ax.axvspan(1e-3, rgmin_rh, color="#f2f2f2", zorder=0, lw=0)


def fig_anisotropy(D, S):
    """a_anisotropy.png: proper-motion anisotropy against radius, one panel per cluster;
    a_anisotropy_overlay.png: all clusters together, and the mean of each group.
    """
    fig, axs = grid(len(D))
    for ax, d in zip(axs, D):
        p = d["p"]
        rp = ratio_points(d)
        ax.axhline(1, color="#444444", lw=0.8)
        for src, mk, col in (("hst", "D", C["hst"]), ("gaia", "o", C["gaia"])):
            s = rp[rp.src == src]
            gd = s[s.good]
            ax.errorbar(gd.R_rh, gd.ratio, gd.e_ratio, fmt=mk, ms=3.5, color=col, lw=0.8)
            bd = s[~s.good]
            if len(bd):
                ax.errorbar(bd.R_rh, bd.ratio, bd.e_ratio, fmt=mk, ms=3.5, color=col, mfc="white", lw=0.8)
        hf = d["hst_faint"]
        if len(hf):
            ax.errorbar(hf.R_rh * 1.03, hf.ratio, hf.e_ratio, fmt="D", ms=3, color=C["hst"], mfc="none",
                        alpha=0.5, lw=0.6)
        gs = rp[(rp.src == "gaia") & rp.good]
        ax.errorbar(gs.R_rh * 1.04, gs.tot, gs.e_tot, fmt="s", ms=3, color=C["tot"], lw=0.7)
        mark_rh(ax, p, d["summ"].get("R_gaia_min_rh"))
        ax.set_xscale("log")
        ax.set_xlim(0.02, 30)
        ax.set_ylim(0.6, 1.5)
        ax.set_title(f"{p['display']}  [{d['group']}]", fontsize=8.5)
    for ax in list(axs)[::5]:
        ax.set_ylabel(r"$\sigma_T/\sigma_R$ (> 1 tangential)")
    for ax in axs[max(0, n_used(axs) - 5):n_used(axs)]:
        ax.set_xlabel(r"projected radius $R/r_h$")
    fig.suptitle(r"(a) Anisotropy of the proper motions. $\sigma_T/\sigma_R$ about the mean: HST bright (orange ◆; open: faint), Gaia DR4 "
                 r"(blue ●; open: < 150 members)."
                 "\n" r"Purple ■: Gaia $\sqrt{\sigma_T^2+\langle v_T\rangle^2}/\sigma_R$ "
                 r"(rotation included). Grey band: too crowded for Gaia; dashed: $r_h$; dash-dot: $r_t$; only $R<0.6\,r_t$ shown",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(OUT, "a_anisotropy.png"))
    plt.close(fig)

    # overlay: groups, then group-wise weighted means in R/r_h bins
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.8), sharey=True)
    eb = np.array([0.03, 0.1, 0.25, 0.5, 1, 2, 4, 8, 16, 40])
    for grp, col in GROUP_C.items():
        allt = []
        for d in D:
            if d["group"] == grp:
                rp = ratio_points(d)
                allt.append(rp[rp.good & (rp.src == "gaia")])
        if allt:
            a = pd.concat(allt)
            xm, ym, em = [], [], []
            for lo, hi in zip(eb[:-1], eb[1:]):
                s_ = a[(a.R_rh >= lo) & (a.R_rh < hi)]
                if len(s_) >= 2:
                    m, e, chi2, n = wmean(s_.tot, s_.e_tot)
                    xm.append(np.sqrt(lo * hi))
                    ym.append(m)
                    em.append(e * np.sqrt(max(chi2, 1)))
            axs[2].errorbar(xm, ym, em, fmt="s-", ms=5, color=col, label=grp)
        allp = []
        for d in D:
            if d["group"] != grp:
                continue
            rp = ratio_points(d)
            rp = rp[rp.good]
            allp.append(rp)
            axs[0].errorbar(rp.R_rh, rp.ratio, rp.e_ratio, fmt="o", ms=2.5, color=col, alpha=0.45, lw=0.5)
        if not allp:
            continue
        a = pd.concat(allp)
        xm, ym, em = [], [], []
        for lo, hi in zip(eb[:-1], eb[1:]):
            s = a[(a.R_rh >= lo) & (a.R_rh < hi)]
            if len(s) >= 2:
                m, e, chi2, n = wmean(s.ratio, s.e_ratio)
                xm.append(np.sqrt(lo * hi))
                ym.append(m)
                em.append(e * np.sqrt(max(chi2, 1)))
        ncl = sum(d["group"] == grp for d in D)
        axs[1].errorbar(xm, ym, em, fmt="o-", ms=5, color=col, label=f"{grp} ({ncl} clusters)")
    for ax in axs:
        ax.axhline(1, color="#444444", lw=0.8)
        ax.axvline(1, color="#999999", ls="--", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlabel(r"projected radius $R/r_h$")
    # the third panel shows a different ratio, so each panel carries its own y label
    about_mean = r"$\sigma_T/\sigma_R$ about the mean motion  (> 1 tangential)"
    axs[0].set_ylabel(about_mean)
    axs[1].set_ylabel(about_mean)
    axs[2].set_ylabel(r"$\sqrt{\sigma_T^2+\langle v_T\rangle^2}\,/\,\sigma_R$  (> 1 tangential)")
    for ax in axs:
        ax.tick_params(labelleft=True)
    axs[0].set_title("every radial bin of every cluster")
    axs[1].set_title("mean of each group, rotation removed")
    axs[1].legend(fontsize=8, loc="lower left")
    axs[2].set_title("mean of each group, rotation included (Gaia)")
    for ax in axs:
        ax.set_ylim(0.65, 1.4)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "a_anisotropy_overlay.png"))
    plt.close(fig)


def fig_sigma(D):
    """b_sigma_norm.png: dispersion profiles in units of the central value against the isotropic King
    model of the same concentration (no fit).
    """
    fig, axs = grid(len(D))
    for ax, d in zip(axs, D):
        p = d["p"]
        s0 = p["sig0"]
        k, c = king_for(p)
        x = k["R"] / k["Rh"]
        ax.plot(x, k["los"], color=C["king"], lw=1, label="King model, line of sight")
        ax.plot(x, k["pm"], color=C["king"], lw=1, ls="--", label="King model, proper motions")
        h, gp, l = d["hst"], d["gaia"], d["los"]
        if len(h):
            ax.errorbar(h.R_rh, h.s1d / s0, h.e_s1d / s0, fmt="D", ms=3, color=C["hst"], lw=0.7, label="HST proper motions")
        if len(gp):
            s = gp[gp.ok]
            ax.errorbar(s.R_rh, s.s1d / s0, s.e_s1d / s0, fmt="o", ms=3, color=C["gaia"], lw=0.7, label="Gaia proper motions")
        if len(l):
            ax.errorbar(l.R_rh, l.s / s0, l.e_s / s0, fmt="s", ms=3, color=C["los"], lw=0.7, label="line of sight")
        mark_rh(ax, p, d["summ"].get("R_gaia_min_rh"))
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.02, 40)
        ax.set_ylim(0.08, 2)
        ax.set_title(f"{p['display']}   ($W_0$ = {k['W0']:.1f})", fontsize=8.5)
    list(axs)[0].legend(fontsize=7, loc="lower left")
    for ax in list(axs)[::5]:
        ax.set_ylabel(r"dispersion $\sigma/\sigma_0$")
    for ax in axs[max(0, n_used(axs) - 5):n_used(axs)]:
        ax.set_xlabel(r"projected radius $R/r_h$")
    fig.suptitle(r"(b) Dispersion profiles in units of the catalogue central value $\sigma_0$ (proper motions: "
                 r"$\sqrt{(\sigma_R^2+\sigma_T^2)/2}$), and the isotropic King model with the catalogue concentration "
                 r"(no fit)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(OUT, "b_sigma_norm.png"))
    plt.close(fig)


def fig_rotation(D):
    """c_rotation.png: rotation in the plane of the sky and along the line of sight."""
    fig, axs = grid(len(D))
    for ax, d in zip(axs, D):
        p = d["p"]
        s0 = p["sig0"]
        ax.axhline(0, color="#444444", lw=0.8)
        gp = d["gaia"]
        if len(gp):
            s = gp[gp.ok]
            ax.errorbar(s.R_rh, s.mT_kms / s0, s.e_mT_kms / s0, fmt="o", ms=3, color=C["gaia"], lw=0.7,
                        label=r"Gaia $\langle v_T\rangle$")
            ax.errorbar(s.R_rh * 1.04, s.mR_kms / s0, s.e_mR_kms / s0, fmt="o", ms=2.5, mfc="white",
                        color=C["gaia"], alpha=0.5, lw=0.5, label=r"Gaia $\langle v_R\rangle$ (test: 0)")
        r = d["rot"]
        if len(r):
            ax.errorbar(r.R_rh, r.A / s0, r.e_A / s0, fmt="s", ms=4, color=C["los"], lw=0.8, label="line of sight, amplitude")
        mark_rh(ax, p, d["summ"].get("R_gaia_min_rh"))
        ax.set_xscale("log")
        ax.set_xlim(0.1, 40)
        ax.set_ylim(-0.65, 0.65)
        ax.set_title(p["display"], fontsize=8.5)
    list(axs)[0].legend(fontsize=7, loc="upper right")
    for ax in list(axs)[::5]:
        ax.set_ylabel(r"rotation $v/\sigma_0$")
    for ax in axs[max(0, n_used(axs) - 5):n_used(axs)]:
        ax.set_xlabel(r"projected radius $R/r_h$")
    fig.suptitle(r"(c) Rotation in units of the central dispersion: mean $v_T$ in the plane of the sky (Gaia; > 0: from east towards "
                 r"north) and amplitude of the line-of-sight rotation", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(OUT, "c_rotation.png"))
    plt.close(fig)


def fig_outer(D, S):
    """d_outer.png: outer dispersion against the tidal radius, with King and Keplerian curves;
    d_outer_slopes.png: measured outer slope against the King slope.
    """
    fig, axs = grid(len(D))
    for ax, d in zip(axs, D):
        p = d["p"]
        s0 = p["sig0"]
        k, c = king_for(p)
        rt_rh = p["rt_pc"] / p["rhl_pc"]
        # King scaled with r_h (as in panel b) and then expressed in catalogue r_t: King's own
        # truncation lies at only ~9-13 R_h, i.e. at 0.2-0.7 of the catalogue (Jacobi) r_t
        xk = k["R"] / k["Rh"] / rt_rh
        ax.plot(xk, k["pm"], color=C["king"], ls="--", lw=1, label="King model, proper motions")
        ax.plot(xk, k["los"], color=C["king"], lw=1, label="King model, line of sight")
        gp, l = d["gaia"], d["los"]
        if len(gp):
            s = gp[gp.ok & (gp.R_rh > 1)]
            x = s.R_rh / rt_rh
            ax.errorbar(x, s.s1d / s0, s.e_s1d / s0, fmt="o", ms=3, color=C["gaia"], lw=0.7, label="Gaia proper motions")
            if len(s):
                x0, y0 = x.values[0], s.s1d.values[0] / s0
                xx = np.geomspace(x0, 1, 20)
                ax.plot(xx, y0 * (xx / x0) ** -0.5, color=C["ref"], ls=":", lw=1, label=r"Keplerian $R^{-1/2}$")
        if len(l):
            s = l[l.R_rh > 1]
            ax.errorbar(s.R_rh / rt_rh, s.s / s0, s.e_s / s0, fmt="s", ms=3, color=C["los"], lw=0.7, label="line of sight")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.01, 1.2)
        ax.set_ylim(0.05, 1.2)
        ax.axvline(1, color="#999999", ls="-.", lw=0.8)
        ax.set_title(p["display"], fontsize=8.5)
    list(axs)[0].legend(fontsize=7, loc="lower left")
    for ax in list(axs)[::5]:
        ax.set_ylabel(r"dispersion $\sigma/\sigma_0$")
    for ax in axs[max(0, n_used(axs) - 5):n_used(axs)]:
        ax.set_xlabel(r"projected radius $R/r_t$")
    fig.suptitle(r"(d) Outer dispersion profile ($R>r_h$) against the tidal radius $r_t$. Dotted: Keplerian fall $R^{-1/2}$ "
                 r"from the first ring outside $r_h$; lines: King model of the catalogue concentration", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(OUT, "d_outer.png"))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.2, 5))
    for s in S:
        sl = s["outer_slope"]
        if not np.isfinite(sl[0]) or "king_outer_slope" not in s:
            continue
        col = GROUP_C[s["group"]]
        ax.errorbar(s["king_outer_slope"], sl[0], sl[1], fmt="o", color=col, ms=5)
        ax.annotate(s["display"].split(" (")[0], (s["king_outer_slope"], sl[0]), fontsize=7,
                    xytext=(4, 2), textcoords="offset points", color="#333333")
    ok = [s for s in S if np.isfinite(s["outer_slope"][0]) and "king_outer_slope" in s]
    xs, ys = [s["king_outer_slope"] for s in ok], [s["outer_slope"][0] for s in ok]
    lim = [min(xs + ys) - 0.15, max(xs + ys) + 0.15]   # wide enough for the line of equality
    ax.plot(lim, lim, color="#444444", lw=0.8)
    ax.axhline(-0.5, color=C["ref"], ls=":", lw=0.8)
    ax.text(max(xs) + 0.14, -0.495, "Keplerian", fontsize=7, color="#555555", ha="right")
    for grp, col in GROUP_C.items():
        ax.plot([], [], "o", color=col, label=grp)
    ax.legend(fontsize=8, loc="lower right")
    ax.set_xlim(min(xs) - 0.1, max(xs) + 0.15)
    ax.set_ylim(min(ys) - 0.1, max(ys) + 0.1)
    ax.set_xlabel(r"slope $d\ln\sigma/d\ln R$ of the isotropic King model, same radii")
    ax.set_ylabel(r"measured slope $d\ln\sigma/d\ln R$ (Gaia, $R>2\,r_h$)")
    ax.set_title("Does the dispersion fall as in a King model? (above the line: more slowly)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "d_outer_slopes.png"))
    plt.close(fig)


def fig_central(D, S):
    """e_central.png: dispersions near the centre, with the influence radius of a black hole of 0.5% of
    the cluster mass. Clusters without HST data are left out.
    """
    Dh = [d for d in D if len(d["hst"])]
    fig, axs = grid(len(Dh))
    for ax, d in zip(axs, Dh):
        p = d["p"]
        s0 = p["sig0"]
        s = [x for x in S if x["name"] == p["name"]][0]
        h = d["hst"]
        h = h[h.R_rh < 1.5]
        ax.errorbar(h.R * 60, h.sR_kms, h.e_sR_kms, fmt="o", ms=3, color=C["gaia"], lw=0.7, label=r"HST $\sigma_R$")
        ax.errorbar(h.R * 60 * 1.03, h.sT_kms, h.e_sT_kms, fmt="s", ms=3, color=C["hst"], lw=0.7, label=r"HST $\sigma_T$")
        hi = d.get("hst_inner", pd.DataFrame())
        if len(hi):
            ax.errorbar(hi.R * 60, hi.s1d, hi.e_s1d, fmt="o", ms=2.5, color="#333333", mfc="white", lw=0.6,
                        label=r"HST, R and T averaged, ~120 stars each")
        l = d["los"]
        l = l[l.R_rh < 1.5]
        if len(l):
            ax.errorbar(l.R * 60, l.s, l.e_s, fmt="^", ms=3, color=C["los"], lw=0.7, label="line of sight")
        k, c = king_for(p)
        x = k["R"] / k["Rh"] * p["rhl_arcmin"] * 60
        ax.plot(x, k["pm"] * s0, color=C["king"], ls="--", lw=1, label=r"King model (catalogue $\sigma_0$)")
        ax.axvline(s["r_infl_arcsec"], color="#c0392b", lw=1, ls=":")
        ax.text(s["r_infl_arcsec"], 0.02, r" $r_{\rm infl}$", transform=ax.get_xaxis_transform(), fontsize=7,
                color="#c0392b")
        ax.axvline(p["rc_arcmin"] * 60, color="#999999", ls=":", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlim(0.5, p["rhl_arcmin"] * 60 * 1.6)
        ax.set_ylim(0, None)
        cen = s.get("central_fine") or s.get("central")   # NGC 6144 has a single HST bin: neither
        rin = cen["R_in_arcsec"] if cen else h.R.values[0] * 60 if len(h) else np.nan
        ax.set_title(f"{p['display']}: innermost bin {rin:.1f}\"", fontsize=8.5)
    list(axs)[0].legend(fontsize=7, loc="lower left")
    for ax in list(axs)[::5]:
        ax.set_ylabel(r"dispersion $\sigma$ [km/s]")
    for ax in axs[max(0, n_used(axs) - 5):n_used(axs)]:
        ax.set_xlabel("projected radius R [arcsec]")
    fig.suptitle(r"(e) Central dispersions inside 1.5 $r_h$. Red dotted: influence radius $r_{\rm infl}=GM_\bullet/\sigma_0^2$ "
                 r"of a black hole of 0.5% of the cluster mass; grey dotted: core radius $r_c$", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(OUT, "e_central.png"))
    plt.close(fig)


def main(names):
    """Load the named clusters, draw figures (a)-(e) and write survey_table.json and survey_table.csv."""
    os.makedirs(OUT, exist_ok=True)
    D = []
    for n in names:
        try:
            D.append(load(n))
        except FileNotFoundError as e:
            print(f"skip {n}: {e}")
    D.sort(key=lambda d: (list(GROUP_C).index(d["group"]), -np.log10(d["p"]["rt_pc"] / d["p"]["rc_pc"])))
    for d in D:
        d["hst_inner"] = inner_hst(d)
        d["pattern"] = pm_pattern(d) if len(d["gaia"]) else pd.DataFrame()
        g.save_csv(d["pattern"], os.path.join(g.INTERIM, f"{d['p']['gaia_name']}_pm_pattern.csv"))
    S = [stats(d) for d in D]
    fig_anisotropy(D, S)
    fig_sigma(D)
    fig_rotation(D)
    fig_outer(D, S)
    fig_central(D, S)
    with open(os.path.join(OUT, "survey_table.json"), "w", encoding="utf-8") as fh:
        json.dump(S, fh, indent=1, default=float, ensure_ascii=False)
    flat = []
    for s in S:
        r = {k: v for k, v in s.items() if not isinstance(v, (list, tuple, dict))}
        for k in [k for k in s if k.startswith("ratio_")]:
            r[k] = s[k][0]
            r["e_" + k] = s[k][1]
            r["chi2_" + k] = s[k][2]
        r["outer_slope"], r["e_outer_slope"] = s["outer_slope"][:2]
        for k in [k for k in s if k.startswith("tot_") or k.startswith("gratio_")]:
            r[k] = s[k][0]
            r["e_" + k] = s[k][1]
        if "vsig_rh" in s:
            r["vsig_rh"], r["e_vsig_rh"], r["vsig_R_rh"] = s["vsig_rh"]
        if "incl" in s:
            r.update({"incl_" + k: v for k, v in s["incl"].items()})
        r["n_pattern_flags"] = len(s.get("pattern_flags", []))
        r["pattern_max_rmsT_over_sigT"] = s.get("pattern_max_rmsT_over_sigT", np.nan)
        for k in ("vT_peak",):
            if k in s:
                r["vT_peak"], r["e_vT_peak"], r["vT_peak_R_rh"] = s[k]
        if "vT_mean_1_3rh" in s:
            r["vT_1_3rh"], r["e_vT_1_3rh"] = s["vT_mean_1_3rh"][:2]
        r["los_A"], r["e_los_A"], r["los_PA0"] = s["los_A_all"][:3]
        if "central" in s:
            r.update({"central_" + k: v for k, v in s["central"].items()})
        if "central_fine" in s:
            r.update({"cfine_" + k: v for k, v in s["central_fine"].items()})
        r["eps"] = s["ellipticity"].get("eps", np.nan)
        r["e_distortion"] = s["ellipticity"].get("e_distortion", np.nan)
        r["faint_over_bright"], r["e_faint_over_bright"] = s["faint_over_bright"]
        flat.append(r)
    pd.DataFrame(flat).to_csv(os.path.join(OUT, "survey_table.csv"), index=False, float_format="%.4g")
    print(pd.DataFrame(flat).to_string())


if __name__ == "__main__":
    # --out DIR writes the figures and table elsewhere (the extended sample goes to
    # figures/survey_ext/, so the 15-cluster figures/survey/ stays as it is):
    #   survey_compare.py --all --out figures/survey_ext
    args = sys.argv[1:]
    if "--out" in args:
        i = args.index("--out")
        OUT = os.path.join(g.ROOT, args[i + 1]) if not os.path.isabs(args[i + 1]) else args[i + 1]
        del args[i:i + 2]
    main(g.survey_names(args) or g.SURVEY)
