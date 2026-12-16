"""Shared helpers for the Phase-D data exploration (see docs/DATA.md).

Contents
--------
* cluster parameters from Baumgardt's tables            -> cluster_params()
* orthographic sky projection and PM transformation      -> sky_to_xy(), pm_to_xy()
  (Gaia Collaboration, Helmi et al. 2018, eq. 2)
* exact perspective correction for the systemic motion   -> perspective_correct()
* extreme-deconvolution (XD) mixture model in PM space   -> xd_membership()
  with a cluster component whose dispersion varies with radius and
  mixture weights that vary per spatial cell (radial bin x PA sector)
* maximum-likelihood dispersion fits with error deconvolution
  (2D PM in (R,T) frame and 1D LOS), optionally with a fixed field
  component                                              -> fit_pm_bin(), fit_los_bin()

Units: angles in degrees unless stated, PMs in mas/yr, velocities in km/s,
distances in kpc. K = 4.740470 km/s per (mas/yr kpc).

Everything here is numpy/scipy only (astropy cannot be loaded on this machine).
"""
import os

import numpy as np
import pandas as pd
from scipy import optimize

K_PM = 4.740470463  # km/s per (mas/yr * kpc)
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
INTERIM = os.path.join(ROOT, "data", "interim")
FIGDIR = os.path.join(ROOT, "figures", "data")

ALIASES = {"47TUC": "NGC_104", "OMEGACEN": "NGC_5139", "M4": "NGC_6121", "M22": "NGC_6656",
           "M5": "NGC_5904", "M55": "NGC_6809", "M12": "NGC_6218", "M10": "NGC_6254",
           "M30": "NGC_7099", "M15": "NGC_7078",
           # extended sample (docs/DATA.md section 16)
           "M3": "NGC_5272", "M13": "NGC_6205", "M107": "NGC_6171", "M71": "NGC_6838",
           "M2": "NGC_7089", "M92": "NGC_6341", "M68": "NGC_4590"}
FILE_NAMES = {"NGC_104": ("NGC104", "ngc104", "ngc0104"),
              "NGC_6752": ("NGC6752", "ngc6752", "ngc6752")}

# survey sample (docs/SURVEY.md)
SURVEY = ["NGC104", "NGC6752", "NGC6121", "NGC6397", "NGC5139", "NGC6656", "NGC5904", "NGC3201",
          "NGC6809", "NGC288", "NGC6218", "NGC6254", "NGC362", "NGC7099", "NGC7078"]
# extended sample (docs/DATA.md section 16, docs/SURVEY.md section 8). Kept in separate
# lists so that every default (`--survey`, survey_compare.py without arguments, ...) still
# means the original 15 clusters and reproduces their outputs.
SURVEY2 = ["NGC5272", "NGC6205", "NGC4372", "NGC6171", "NGC6838", "NGC6362", "NGC2808", "NGC7089"]
SURVEY3 = ["NGC6341", "NGC6352", "NGC6144", "NGC4590", "NGC6723"]
DISPLAY = {"NGC_104": "47 Tuc (NGC 104)", "NGC_5139": "ω Cen (NGC 5139)", "NGC_6121": "M4 (NGC 6121)",
           "NGC_6656": "M22 (NGC 6656)", "NGC_5904": "M5 (NGC 5904)", "NGC_6809": "M55 (NGC 6809)",
           "NGC_6218": "M12 (NGC 6218)", "NGC_6254": "M10 (NGC 6254)", "NGC_7099": "M30 (NGC 7099)",
           "NGC_7078": "M15 (NGC 7078)",
           "NGC_5272": "M3 (NGC 5272)", "NGC_6205": "M13 (NGC 6205)", "NGC_6171": "M107 (NGC 6171)",
           "NGC_6838": "M71 (NGC 6838)", "NGC_7089": "M2 (NGC 7089)", "NGC_6341": "M92 (NGC 6341)",
           "NGC_4590": "M68 (NGC 4590)"}


def survey_names(args):
    """Expand the sample flags used by the scripts: --survey (the original 15), --survey2
    (8 extension clusters), --survey3 (5 second-priority clusters), --ext (= 2 + 3); other
    arguments are cluster names and are kept as given."""
    out = []
    for a in args:
        out += {"--survey": SURVEY, "--survey2": SURVEY2, "--survey3": SURVEY3,
                "--ext": SURVEY2 + SURVEY3, "--all": SURVEY + SURVEY2 + SURVEY3}.get(a, [a])
    return out


def canonical_name(name):
    """'NGC6121', 'NGC 6121', 'NGC_6121', 'M4' -> 'NGC_6121'."""
    s = name.upper().replace(" ", "").replace("_", "")
    if s in ALIASES:
        return ALIASES[s]
    if s.startswith("NGC"):
        return "NGC_" + str(int(s[3:]))
    return name


def file_names(key):
    """(gaia/interim name, Baumgardt per-star RV file stem, HACKS name)."""
    if key in FILE_NAMES:
        return FILE_NAMES[key]
    num = key.split("_")[1]
    return f"NGC{num}", f"ngc{num}", f"ngc{int(num):04d}"


def display_name(name):
    key = canonical_name(name)
    return DISPLAY.get(key, key.replace("_", " "))


# ---------------------------------------------------------------------------
# Cluster parameters
# ---------------------------------------------------------------------------
def _read_baumgardt_table(path):
    """Whitespace table with '#' header lines; first column is the name."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            rows.append(line.split())
    return rows


def cluster_params(name):
    """Return dict of reference parameters (Baumgardt database) for a cluster."""
    key = canonical_name(name)
    comb = {r[0]: r for r in _read_baumgardt_table(os.path.join(RAW, "baumgardt", "combined_table.txt"))}
    orb = {r[0]: r for r in _read_baumgardt_table(os.path.join(RAW, "baumgardt", "orbits_table.txt"))}
    c, o = comb[key], orb[key]
    # 1-based column numbers as in the file headers; the rotation columns (35-37) are missing
    # for clusters without a rotation measurement (NGC 6144, NGC 6352) -> NaN
    f = lambda r, i: float(r[i - 1]) if len(r) >= i else np.nan
    fn = file_names(key)
    p = dict(
        name=key, gaia_name=fn[0], bm_name=fn[1], hst_name=fn[2], display=display_name(key),
        ra0=f(o, 2), dec0=f(o, 3), D=f(c, 4), eD=f(c, 5),
        rv0=f(o, 9), erv0=f(o, 10), pmra0=f(o, 11), epmra0=f(o, 12), pmdec0=f(o, 13), epmdec0=f(o, 14),
        mass=f(c, 10), rc_pc=f(c, 16), rhl_pc=f(c, 17), rhm_pc=f(c, 18), rt_pc=f(c, 19),
        sig0=f(c, 31), vesc=f(c, 32), A_rot=f(c, 35), eA_rot=f(c, 36),
    )
    pc_per_arcmin = p["D"] * 1e3 * np.pi / (180 * 60)
    p["pc_per_arcmin"] = pc_per_arcmin
    for k in ("rc", "rhl", "rhm", "rt"):
        p[k + "_arcmin"] = p[k + "_pc"] / pc_per_arcmin
    p["kms_per_masyr"] = K_PM * p["D"]
    return p


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------
def unit_vectors(ra, dec):
    """Position unit vector n and local east/north unit vectors (each (N,3))."""
    a, d = np.deg2rad(np.asarray(ra, float)), np.deg2rad(np.asarray(dec, float))
    ca, sa, cd, sd = np.cos(a), np.sin(a), np.cos(d), np.sin(d)
    n = np.stack([cd * ca, cd * sa, sd], -1)
    e_a = np.stack([-sa, ca, np.zeros_like(a)], -1)
    e_d = np.stack([-sd * ca, -sd * sa, cd], -1)
    return n, e_a, e_d


def sky_to_xy(ra, dec, ra0, dec0):
    """Orthographic projection (Helmi+2018 eq. 2). Returns x (east), y (north) in degrees."""
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    a0, d0 = np.deg2rad(ra0), np.deg2rad(dec0)
    x = np.cos(d) * np.sin(a - a0)
    y = np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a - a0)
    return np.rad2deg(x), np.rad2deg(y)


def pm_jacobian(ra, dec, ra0, dec0):
    """2x2 matrices J (N,2,2) mapping (pmra*, pmdec) -> (mux, muy) (Helmi+2018 eq. 2)."""
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    a0, d0 = np.deg2rad(ra0), np.deg2rad(dec0)
    da = a - a0
    J = np.empty(np.shape(a) + (2, 2))
    J[..., 0, 0] = np.cos(da)
    J[..., 0, 1] = -np.sin(d) * np.sin(da)
    J[..., 1, 0] = np.sin(d0) * np.sin(da)
    J[..., 1, 1] = np.cos(d) * np.cos(d0) + np.sin(d) * np.sin(d0) * np.cos(da)
    return J


def systemic_velocity_vector(ra0, dec0, D, pmra0, pmdec0, rv0):
    """Cluster 3D velocity (km/s) in equatorial Cartesian coordinates."""
    n0, ea0, ed0 = unit_vectors(ra0, dec0)
    return rv0 * n0 + K_PM * D * (pmra0 * ea0 + pmdec0 * ed0)


def perspective_terms(ra, dec, p, pmra0=None, pmdec0=None, rv0=None):
    """Apparent (pmra*, pmdec, rv) each star would have if it moved with the
    cluster's systemic 3D velocity and sat at the cluster distance."""
    pmra0 = p["pmra0"] if pmra0 is None else pmra0
    pmdec0 = p["pmdec0"] if pmdec0 is None else pmdec0
    rv0 = p["rv0"] if rv0 is None else rv0
    V = systemic_velocity_vector(p["ra0"], p["dec0"], p["D"], pmra0, pmdec0, rv0)
    n, ea, ed = unit_vectors(ra, dec)
    return (ea @ V) / (K_PM * p["D"]), (ed @ V) / (K_PM * p["D"]), n @ V


def add_cluster_frame(df, p, pmra0=None, pmdec0=None, rv0=None, pm=True,
                      ra="ra", dec="dec"):
    """Add x, y [deg], R [arcmin], R_pc, PA [deg, N through E] and, if pm, the
    perspective-corrected PMs in the cluster frame: mux, muy, muR, muT and
    their 2x2 error covariances (cxx, cxy, cyy, cRR, cRT, cTT) [mas/yr]^2.

    muT > 0 means motion from +x (east) towards +y (north), i.e. counter-clockwise
    in the (x=E, y=N) plane = towards decreasing PA."""
    x, y = sky_to_xy(df[ra].values, df[dec].values, p["ra0"], p["dec0"])
    df["x"], df["y"] = x, y
    Rdeg = np.hypot(x, y)
    df["R"] = Rdeg * 60.0
    df["R_pc"] = np.deg2rad(Rdeg) * p["D"] * 1e3
    df["PA"] = np.rad2deg(np.arctan2(x, y)) % 360.0
    pra, pde, prv = perspective_terms(df[ra].values, df[dec].values, p, pmra0, pmdec0, rv0)
    df["rv_persp"] = prv
    if not pm:
        return df
    dpa = df["pmra"].values - pra
    dpd = df["pmdec"].values - pde
    J = pm_jacobian(df[ra].values, df[dec].values, p["ra0"], p["dec0"])
    mux = J[:, 0, 0] * dpa + J[:, 0, 1] * dpd
    muy = J[:, 1, 0] * dpa + J[:, 1, 1] * dpd
    ea, ed = df["pmra_error"].values, df["pmdec_error"].values
    rho = df["pmra_pmdec_corr"].fillna(0).values if "pmra_pmdec_corr" in df else 0.0
    C = np.zeros((len(df), 2, 2))
    C[:, 0, 0], C[:, 1, 1] = ea ** 2, ed ** 2
    C[:, 0, 1] = C[:, 1, 0] = rho * ea * ed
    Cxy = J @ C @ np.transpose(J, (0, 2, 1))
    df["mux"], df["muy"] = mux, muy
    df["cxx"], df["cxy"], df["cyy"] = Cxy[:, 0, 0], Cxy[:, 0, 1], Cxy[:, 1, 1]
    rot_to_RT(df)
    return df


def rot_to_RT(df):
    """(mux, muy, cov) -> (muR, muT, cov) using position angle in the x-y plane."""
    x, y = df["x"].values, df["y"].values
    R = np.hypot(x, y)
    R = np.where(R > 0, R, 1e-12)
    c, s = x / R, y / R           # unit radial vector (c, s); tangential (-s, c)
    mux, muy = df["mux"].values, df["muy"].values
    df["muR"] = c * mux + s * muy
    df["muT"] = -s * mux + c * muy
    cxx, cxy, cyy = df["cxx"].values, df["cxy"].values, df["cyy"].values
    df["cRR"] = c * c * cxx + 2 * c * s * cxy + s * s * cyy
    df["cTT"] = s * s * cxx - 2 * c * s * cxy + c * c * cyy
    df["cRT"] = -c * s * cxx + (c * c - s * s) * cxy + c * s * cyy
    return df


def angsep_arcsec(ra1, dec1, ra2, dec2):
    """Great-circle separation (haversine), arcsec."""
    a1, d1, a2, d2 = map(np.deg2rad, (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((a2 - a1) / 2) ** 2
    return np.rad2deg(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600


def crossmatch(ra1, dec1, ra2, dec2, radius_arcsec, ra0, dec0):
    """Nearest neighbour of each catalogue-1 source in catalogue 2 (within radius).
    Uses a k-d tree on orthographic (x, y) about (ra0, dec0) then checks the exact
    separation. Returns (idx2 or -1, sep_arcsec)."""
    from scipy.spatial import cKDTree
    x1, y1 = sky_to_xy(np.asarray(ra1), np.asarray(dec1), ra0, dec0)
    x2, y2 = sky_to_xy(np.asarray(ra2), np.asarray(dec2), ra0, dec0)
    tree = cKDTree(np.c_[x2, y2] * 3600)
    d, j = tree.query(np.c_[x1, y1] * 3600, k=1, distance_upper_bound=2 * radius_arcsec)
    ok = np.isfinite(d)
    sep = np.full(len(x1), np.inf)
    sep[ok] = angsep_arcsec(np.asarray(ra1)[ok], np.asarray(dec1)[ok],
                            np.asarray(ra2)[j[ok]], np.asarray(dec2)[j[ok]])
    idx = np.where(sep <= radius_arcsec, j, -1)
    return idx, sep


# ---------------------------------------------------------------------------
# 2x2 Gaussian helpers (vectorised)
# ---------------------------------------------------------------------------
def _inv2(a, b, d):
    det = a * d - b * b
    return d / det, -b / det, a / det, det


def logN2(dx, dy, a, b, d):
    """log N((dx,dy) | 0, [[a,b],[b,d]])."""
    ia, ib, id_, det = _inv2(a, b, d)
    q = ia * dx * dx + 2 * ib * dx * dy + id_ * dy * dy
    return -np.log(2 * np.pi) - 0.5 * np.log(det) - 0.5 * q


# ---------------------------------------------------------------------------
# XD membership model
# ---------------------------------------------------------------------------
def xd_membership(u, S, rbin, cell, n_rbin, n_cell, field_init, sig_init=0.3,
                  n_iter=300, tol=1e-7, verbose=True, fix_cluster_mean=False):
    """Extreme-deconvolution mixture in 2D PM space.

    u      (N,2)  perspective-corrected PMs relative to the adopted systemic PM
    S      (N,3)  error covariance (a, b, d) = (cxx, cxy, cyy) incl. any floor
    rbin   (N,)   radial bin index (cluster dispersion is isotropic, per radial bin)
    cell   (N,)   spatial cell index (mixture weights are per cell)
    field_init list of (mean(2,), cov(2,2)) for the field components

    Components: 0 = cluster N(m0, s_b^2 I + S_i); k>=1 = field N(m_k, T_k + S_i).
    Returns dict with parameters, per-star log-likelihood of each component
    (deconvolved), posterior membership q (N,K)."""
    N = len(u)
    Kf = len(field_init)
    Kc = Kf + 1
    m = np.zeros((Kc, 2))
    T = np.zeros((Kc, 2, 2))
    for k, (mk, Tk) in enumerate(field_init, start=1):
        m[k], T[k] = mk, Tk
    s2 = np.full(n_rbin, sig_init ** 2)
    w = np.full((n_cell, Kc), 1.0 / Kc)
    a, b, d = S[:, 0], S[:, 1], S[:, 2]
    ll_old = -np.inf
    for it in range(n_iter):
        # E-step
        logL = np.empty((N, Kc))
        sc = s2[rbin]
        logL[:, 0] = logN2(u[:, 0] - m[0, 0], u[:, 1] - m[0, 1], a + sc, b, d + sc)
        for k in range(1, Kc):
            logL[:, k] = logN2(u[:, 0] - m[k, 0], u[:, 1] - m[k, 1],
                               a + T[k, 0, 0], b + T[k, 0, 1], d + T[k, 1, 1])
        lw = np.log(np.clip(w[cell], 1e-300, None)) + logL
        mx = lw.max(1, keepdims=True)
        lse = mx[:, 0] + np.log(np.exp(lw - mx).sum(1))
        q = np.exp(lw - lse[:, None])
        ll = lse.sum()
        if verbose and (it % 25 == 0):
            print(f"   XD it {it:4d}  lnL = {ll:.3f}  s_b = {np.round(np.sqrt(s2), 3)}", flush=True)
        if abs(ll - ll_old) < tol * abs(ll):
            break
        ll_old = ll
        # M-step: weights per cell
        for c in range(n_cell):
            sel = cell == c
            if sel.any():
                w[c] = q[sel].sum(0) / sel.sum()
        # cluster: isotropic T = s_b^2 I per radial bin
        Tc_a, Tc_d = sc, sc
        Ma, Mb, Md = a + Tc_a, b, d + Tc_d
        ia, ib, id_, _ = _inv2(Ma, Mb, Md)
        # G = T M^-1 = s2 * M^-1
        Ga, Gb, Gd = sc * ia, sc * ib, sc * id_
        du0, du1 = u[:, 0] - m[0, 0], u[:, 1] - m[0, 1]
        b0 = m[0, 0] + Ga * du0 + Gb * du1
        b1 = m[0, 1] + Gb * du0 + Gd * du1
        # B = T - G T = s2 I - s2^2 M^-1 ; trace
        trB = 2 * sc - sc * sc * (ia + id_)
        q0 = q[:, 0]
        if not fix_cluster_mean:
            m[0] = [np.sum(q0 * b0) / q0.sum(), np.sum(q0 * b1) / q0.sum()]
        tr = (b0 - m[0, 0]) ** 2 + (b1 - m[0, 1]) ** 2 + trB
        for r in range(n_rbin):
            sel = rbin == r
            qs = q0[sel].sum()
            if qs > 5:
                s2[r] = max(np.sum(q0[sel] * tr[sel]) / (2 * qs), 1e-6)
        # field components: full covariance
        for k in range(1, Kc):
            Ta, Tb, Td = T[k, 0, 0], T[k, 0, 1], T[k, 1, 1]
            ia, ib, id_, _ = _inv2(a + Ta, b + Tb, d + Td)
            # G = T Minv
            Gaa = Ta * ia + Tb * ib
            Gab = Ta * ib + Tb * id_
            Gba = Tb * ia + Td * ib
            Gbb = Tb * ib + Td * id_
            du0, du1 = u[:, 0] - m[k, 0], u[:, 1] - m[k, 1]
            bk0 = m[k, 0] + Gaa * du0 + Gab * du1
            bk1 = m[k, 1] + Gba * du0 + Gbb * du1
            # B = T - G T
            Baa = Ta - (Gaa * Ta + Gab * Tb)
            Bab = Tb - (Gaa * Tb + Gab * Td)
            Bbb = Td - (Gba * Tb + Gbb * Td)
            qk = q[:, k]
            Q = qk.sum()
            mk = np.array([np.sum(qk * bk0), np.sum(qk * bk1)]) / Q
            e0, e1 = bk0 - mk[0], bk1 - mk[1]
            T[k, 0, 0] = np.sum(qk * (e0 * e0 + Baa)) / Q
            T[k, 0, 1] = T[k, 1, 0] = np.sum(qk * (e0 * e1 + Bab)) / Q
            T[k, 1, 1] = np.sum(qk * (e1 * e1 + Bbb)) / Q
            m[k] = mk
    return dict(m=m, T=T, s2=s2, w=w, q=q, logL=logL, lnL=ll, n_iter=it)


def xd_component_loglik(u, S, rbin, cell, fit):
    """Per-star log-likelihood of each component for (possibly new) stars."""
    m, T, s2, w = fit["m"], fit["T"], fit["s2"], fit["w"]
    a, b, d = S[:, 0], S[:, 1], S[:, 2]
    Kc = len(m)
    logL = np.empty((len(u), Kc))
    sc = s2[rbin]
    logL[:, 0] = logN2(u[:, 0] - m[0, 0], u[:, 1] - m[0, 1], a + sc, b, d + sc)
    for k in range(1, Kc):
        logL[:, k] = logN2(u[:, 0] - m[k, 0], u[:, 1] - m[k, 1],
                           a + T[k, 0, 0], b + T[k, 0, 1], d + T[k, 1, 1])
    lw = np.log(np.clip(w[cell], 1e-300, None)) + logL
    mx = lw.max(1, keepdims=True)
    lse = mx[:, 0] + np.log(np.exp(lw - mx).sum(1))
    q = np.exp(lw - lse[:, None])
    # field likelihood (mixture of field components, weights renormalised in cell)
    wf = w[cell][:, 1:]
    wf = wf / np.clip(wf.sum(1, keepdims=True), 1e-300, None)
    lf = logL[:, 1:] + np.log(np.clip(wf, 1e-300, None))
    mxf = lf.max(1, keepdims=True)
    logLf = mxf[:, 0] + np.log(np.exp(lf - mxf).sum(1))
    return q, logL, logLf


# ---------------------------------------------------------------------------
# Maximum-likelihood moments in a bin
# ---------------------------------------------------------------------------
def _num_hessian(f, x, h=1e-3):
    """Matrix of second derivatives of f at x by central differences of step h."""
    n = len(x)
    H = np.zeros((n, n))
    f0 = f(x)
    for i in range(n):
        for j in range(i, n):
            ei = np.zeros(n)
            ei[i] = h
            ej = np.zeros(n)
            ej[j] = h
            if i == j:
                H[i, i] = (f(x + ei) - 2 * f0 + f(x - ei)) / h ** 2
            else:
                H[i, j] = H[j, i] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej)
                                     + f(x - ei - ej)) / (4 * h * h)
    return H


def _fit(nll, x0, fix_first_fallback=False):
    """Minimise a negative log-likelihood and return the solution with its covariance matrix.

    Nelder-Mead finds the minimum, BFGS polishes it, and the inverse Hessian gives the covariance. With
    fix_first_fallback, if the Hessian cannot be inverted because the first parameter (the mixture
    fraction) ran to its limit, the other errors are computed with that parameter held fixed.
    """
    r = optimize.minimize(nll, x0, method="Nelder-Mead",
                          options=dict(maxiter=20000, maxfev=20000, xatol=1e-6, fatol=1e-6))
    r = optimize.minimize(nll, r.x, method="BFGS")
    x = r.x

    def _cov(f, xx):
        """Inverse Hessian of f at xx; raises LinAlgError if it is not a valid covariance."""
        H = _num_hessian(f, xx)
        c = np.linalg.inv(H)
        if not np.all(np.isfinite(c)) or np.any(np.diag(c) < 0):
            raise np.linalg.LinAlgError
        return c

    try:
        cov = _cov(nll, x)
    except np.linalg.LinAlgError:
        cov = np.full((len(x), len(x)), np.nan)
        if fix_first_fallback and len(x) > 1:
            # typically the mixture fraction ran to 0 or 1: errors with it held fixed
            try:
                cov[1:, 1:] = _cov(lambda t: nll(np.r_[x[0], t]), x[1:])
            except np.linalg.LinAlgError:
                pass
    return x, cov


def fit_pm_bin(muR, muT, cRR, cRT, cTT, logLf=None, eta0=0.95, fix_mean=False, s_init=None, w_init=None):
    """ML fit of a 2D Gaussian with diagonal intrinsic dispersion (sR, sT) and mean
    (mR, mT) in the (R,T) frame, convolved with each star's error covariance.
    If logLf (per-star log field likelihood) is given, fit a mixture with member
    fraction eta. Returns dict with values and 1-sigma errors (from the Hessian)."""
    use_mix = logLf is not None

    def unpack(t):
        """Fit parameters -> (member fraction, mean v_R, mean v_T, sigma_R, sigma_T)."""
        i = 0
        if use_mix:
            eta = 1 / (1 + np.exp(-t[0]))
            i = 1
        else:
            eta = 1.0
        if fix_mean:
            mR = mT = 0.0
        else:
            mR, mT = t[i], t[i + 1]
            i += 2
        sR, sT = np.exp(t[i]), np.exp(t[i + 1])
        return eta, mR, mT, sR, sT

    def nll(t):
        """-ln L: Gaussian cluster, convolved with each star's error ellipse, plus the field density."""
        eta, mR, mT, sR, sT = unpack(t)
        lc = logN2(muR - mR, muT - mT, cRR + sR * sR, cRT, cTT + sT * sT)
        if use_mix:
            eta = min(max(eta, 1e-12), 1 - 1e-12)
            l = np.logaddexp(np.log(eta) + lc, np.log1p(-eta) + logLf)
        else:
            l = lc
        return -np.sum(l)

    if s_init is None:
        # robust initial dispersion from the (weighted) likely members
        w = np.ones_like(muR) if w_init is None else w_init
        sel = w > 0.5 if np.sum(w > 0.5) > 10 else np.ones_like(muR, bool)
        v2 = np.median(np.r_[muR[sel], muT[sel]] ** 2) / 0.455 - np.median(np.r_[cRR[sel], cTT[sel]])
        s_init = np.sqrt(max(v2, 1e-4))
    s0 = np.log(max(s_init, 0.01))
    eta0 = min(max(eta0, 1e-3), 1 - 1e-3)
    x0 = ([np.log(eta0 / (1 - eta0))] if use_mix else []) + ([] if fix_mean else [0.0, 0.0]) + [s0, s0]
    x, cov = _fit(nll, np.array(x0, float), fix_first_fallback=use_mix)
    eta, mR, mT, sR, sT = unpack(x)
    i = 1 if use_mix else 0
    out = dict(n=len(muR), eta=eta, mR=mR, mT=mT, sR=sR, sT=sT)
    if not fix_mean:
        out["e_mR"], out["e_mT"] = np.sqrt(cov[i, i]), np.sqrt(cov[i + 1, i + 1])
        i += 2
    out["e_sR"] = sR * np.sqrt(cov[i, i])
    out["e_sT"] = sT * np.sqrt(cov[i + 1, i + 1])
    vr = cov[i, i] + cov[i + 1, i + 1] - 2 * cov[i, i + 1]
    out["ratio"] = sT / sR
    out["e_ratio"] = sT / sR * np.sqrt(vr)
    out["e_eta"] = (eta * (1 - eta) * np.sqrt(cov[0, 0])) if use_mix else 0.0
    return out


def fit_los_bin(v, ev, v_out=None, s_out=None, eta0=0.97, fixed_mean=None):
    """ML fit of mean and dispersion of LOS velocities with per-star errors.
    Optional outlier/field Gaussian N(v_out, s_out^2) with free fraction."""
    use_mix = v_out is not None

    def unpack(t):
        """Fit parameters -> (member fraction, mean velocity, dispersion)."""
        i = 0
        eta = 1 / (1 + np.exp(-t[0])) if use_mix else 1.0
        i = 1 if use_mix else 0
        if fixed_mean is None:
            mu = t[i]
            i += 1
        else:
            mu = fixed_mean
        return eta, mu, np.exp(t[i])

    def nll(t):
        """-ln L: Gaussian cluster plus a broad Gaussian background, both convolved with each star's error."""
        eta, mu, s = unpack(t)
        var = s * s + ev * ev
        lc = -0.5 * np.log(2 * np.pi * var) - 0.5 * (v - mu) ** 2 / var
        if use_mix:
            vf = s_out ** 2 + ev * ev
            lf = -0.5 * np.log(2 * np.pi * vf) - 0.5 * (v - v_out) ** 2 / vf
            eta = min(max(eta, 1e-12), 1 - 1e-12)
            l = np.logaddexp(np.log(eta) + lc, np.log1p(-eta) + lf)
        else:
            l = lc
        return -np.sum(l)

    mu0 = np.median(v) if fixed_mean is None else fixed_mean
    s0 = np.log(max(1.4826 * np.median(np.abs(v - np.median(v))), 0.3))
    x0 = ([np.log(eta0 / (1 - eta0))] if use_mix else []) + ([mu0] if fixed_mean is None else []) + [s0]
    x, cov = _fit(nll, np.array(x0, float), fix_first_fallback=use_mix)
    eta, mu, s = unpack(x)
    i = 1 if use_mix else 0
    out = dict(n=len(v), eta=eta, mu=mu, s=s)
    if fixed_mean is None:
        out["e_mu"] = np.sqrt(cov[i, i])
        i += 1
    out["e_s"] = s * np.sqrt(cov[i, i])
    return out


def fit_los_rotation(v, ev, pa_deg, v_out=None, s_out=None, eta0=0.97):
    """v = v0 + A sin(PA - PA0) + N(0, s^2 + ev^2) [+ outlier component].
    Returns v0, A (>=0), PA0 [deg], s with errors."""
    pa = np.deg2rad(pa_deg)
    use_mix = v_out is not None

    def model(t):
        """Mean velocity at each star's position angle (constant + sinusoid) and the dispersion."""
        i = 1 if use_mix else 0
        v0, a1, a2, ls = t[i:i + 4]
        return v0 + a1 * np.sin(pa) + a2 * np.cos(pa), np.exp(ls)

    def nll(t):
        """-ln L of the sinusoid + dispersion, with the broad background if a mixture is used."""
        mu, s = model(t)
        var = s * s + ev * ev
        lc = -0.5 * np.log(2 * np.pi * var) - 0.5 * (v - mu) ** 2 / var
        if use_mix:
            eta = min(max(1 / (1 + np.exp(-t[0])), 1e-12), 1 - 1e-12)
            vf = s_out ** 2 + ev * ev
            lf = -0.5 * np.log(2 * np.pi * vf) - 0.5 * (v - v_out) ** 2 / vf
            lc = np.logaddexp(np.log(eta) + lc, np.log1p(-eta) + lf)
        return -np.sum(lc)

    # robust starting dispersion (the plain std is dominated by outliers in large samples,
    # e.g. omega Cen, and sent the optimiser to a spurious s ~ 470 km/s solution)
    s_rob = 1.4826 * np.median(np.abs(v - np.median(v)))
    x0 = ([np.log(eta0 / (1 - eta0))] if use_mix else []) + [np.median(v), 0.0, 0.0,
                                                               np.log(s_rob + 0.1)]
    x, cov = _fit(nll, np.array(x0, float), fix_first_fallback=use_mix)
    i = 1 if use_mix else 0
    v0, a1, a2, ls = x[i:i + 4]
    # A sin(PA - PA0) = A cos PA0 sin PA - A sin PA0 cos PA  =>  a1 = A cos PA0, a2 = -A sin PA0
    A = np.hypot(a1, a2)
    PA0 = np.rad2deg(np.arctan2(-a2, a1)) % 360
    c = cov[i + 1:i + 3, i + 1:i + 3]
    gA = np.array([a1, a2]) / max(A, 1e-12)
    eA = np.sqrt(gA @ c @ gA) if np.all(np.isfinite(c)) else np.nan
    gP = np.array([a2, -a1]) / max(A * A, 1e-12)   # d(atan2(-a2,a1))
    ePA = np.rad2deg(np.sqrt(abs(gP @ c @ gP))) if np.all(np.isfinite(c)) else np.nan
    return dict(n=len(v), v0=v0, e_v0=np.sqrt(cov[i, i]), A=A, e_A=eA, PA0=PA0, e_PA0=ePA,
                s=np.exp(ls), e_s=np.exp(ls) * np.sqrt(cov[i + 3, i + 3]))


def equal_number_edges(R, n_per_bin, rmin=None, rmax=None, min_last=None):
    """Radial bin edges containing ~n_per_bin objects each."""
    R = np.sort(np.asarray(R))
    if rmin is not None:
        R = R[R >= rmin]
    if rmax is not None:
        R = R[R <= rmax]
    nb = max(int(len(R) // n_per_bin), 1)
    qs = np.linspace(0, 1, nb + 1)
    e = np.quantile(R, qs)
    e[0] = R[0] * 0.999 if rmin is None else rmin
    e[-1] = R[-1] * 1.001 if rmax is None else rmax
    return np.unique(e)


def save_csv(df, path, **kw):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, index=False, float_format="%.7g", **kw)
