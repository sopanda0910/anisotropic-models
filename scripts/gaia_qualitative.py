"""Qualitative, star-level look at the Gaia DR4 kinematics of the survey clusters
(docs/GAIA_QUALITATIVE.md). No model fitting: the reference models are fixed isotropic /
radial / tangential / rotating lowered-isothermal models used only for their shapes.

Usage (from the project root):
  PYTHONPATH=. .venv/Scripts/python scripts/gaia_qualitative.py models      # reference model shapes
  PYTHONPATH=. .venv/Scripts/python scripts/gaia_qualitative.py run [NGCxxx ...]   # per-cluster numbers
  PYTHONPATH=. .venv/Scripts/python scripts/gaia_qualitative.py figs        # figures + summary
  PYTHONPATH=. .venv/Scripts/python scripts/gaia_qualitative.py run --survey2   # extension clusters
  PYTHONPATH=. .venv/Scripts/python scripts/gaia_qualitative.py figs --ext-figs # all clusters -> figures/gaia_qual_ext/
  PYTHONPATH=. .venv/Scripts/python scripts/gaia_qualitative.py all
Partial re-runs: `shape`, `mass`, `pops` [NGCxxx ...] redo only that part (run needs ~10-40 min per
large cluster; run several clusters in parallel processes).

Outputs: figures/gaia_qual/*.png, *.csv, summary.json.

Methods (details in docs/GAIA_QUALITATIVE.md)
---------------------------------------------
* Membership-robust mixture. In each radial bin all `pass_kin` stars inside a PM window
  |mu| < mu_w (~6-7 sigma) are fitted with  eta * cluster + (1-eta) * field. The field PDF is
  the error-convolved XD field model (logLf), renormalised to the window, so its amplitude is
  set locally by the stars in the window (a sideband) and its shape by the global XD fit.
  p_mem is NOT used, so stars in the non-Gaussian wings are not pushed into the field.
* Shape: the cluster component is a Gram-Charlier series per axis,
      f(v) = N(v | m, s^2) [1 + h3 He3(w)/sqrt(6) + h4 He4(w)/sqrt(24)],   w = (v-m)/s,
  for which s is the exact dispersion and the excess kurtosis is exactly sqrt(24) h4.
  Convolution with a Gaussian error e is analytic (S^2 = s^2 + e^2):
      N(v|m,S^2) [1 + h3 (s/S)^3 He3(W)/sqrt(6) + h4 (s/S)^4 He4(W)/sqrt(24)],  W = (v-m)/S.
  The R-T error correlation is neglected in this term (|rho_err| is small).
* Stars with 1D PM error > max(0.7 sigma_bin, 0.03 mas/yr) are dropped from the shape / tail
  analyses (error-based selection, independent of velocity).
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import optimize  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import gcdata as g  # noqa: E402

OUT = os.path.join(g.ROOT, "figures", "gaia_qual")
os.makedirs(OUT, exist_ok=True)
G_PC = 4.30091e-3            # pc (km/s)^2 / Msun
FLOOR = 0.01                 # mas/yr, as in prepare_gaia
SQ6, SQ24 = np.sqrt(6.0), np.sqrt(24.0)
C = dict(gaia="#257de0", naive="#999999", e13="#f47230", bright="#00b894", king="#444444",
         michie="#ec4647", tang="#6a4ce2", rot="#f4b400", R="#257de0", T="#ec4647")
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
                     "axes.edgecolor": "#888888", "legend.frameon": False, "savefig.dpi": 150,
                     "lines.linewidth": 1.5})
SHORT = {"NGC104": "47 Tuc", "NGC5139": "ω Cen", "NGC6121": "M4", "NGC6656": "M22", "NGC5904": "M5",
         "NGC6809": "M55", "NGC6218": "M12", "NGC6254": "M10", "NGC7099": "M30", "NGC7078": "M15",
         "NGC5272": "M3", "NGC6205": "M13", "NGC6171": "M107", "NGC6838": "M71", "NGC7089": "M2",
         "NGC6341": "M92", "NGC4590": "M68"}
# clusters with the best Gaia data (many members outside the crowding limit, nearby)
BEST = ["NGC104", "NGC5139", "NGC6752", "NGC6397", "NGC6121", "NGC6656", "NGC3201", "NGC6809", "NGC5904"]


def short(n):
    return SHORT.get(n, n.replace("NGC", "NGC "))


# ===================================================================== data access
def load(name, err_scale=1.0):
    """Read one cluster: parameters p, all stars G, kinematic sample K, membership model xd, profile prof.

    The proper-motion errors are multiplied by err_scale (1.3 tests underestimated errors) and the
    systematic floor FLOOR is added in quadrature.
    """
    p = g.cluster_params(name)
    gn = p["gaia_name"]
    G = pd.read_csv(os.path.join(g.INTERIM, gn + "_gaia.csv.gz"))
    K = G[G.pass_kin.astype(bool)].copy()
    k2 = err_scale ** 2
    K["cRR"] = K.cRR * k2 + FLOOR ** 2
    K["cTT"] = K.cTT * k2 + FLOOR ** 2
    K["cRT"] = K.cRT * k2
    K["e1"] = np.sqrt(0.5 * (K.cRR + K.cTT))
    K["mu"] = np.hypot(K.muR, K.muT)
    summ = json.load(open(os.path.join(g.INTERIM, gn + "_explore_summary.json")))
    xd = dict(np.load(os.path.join(g.INTERIM, gn + "_gaia_xd.npz"), allow_pickle=True))
    prof = pd.read_csv(os.path.join(g.INTERIM, gn + "_prof_gaia.csv"))
    p["R_gmin"] = summ["R_gaia_min_arcmin"]
    p["summ"] = summ
    return p, G, K, xd, prof


def sigma_ref(prof, p):
    """Smooth reference 1D sigma(R) [mas/yr] and <v_T>(R) from the pipeline's Gaussian profile."""
    d = prof[(prof.n_mem >= 25) & np.isfinite(prof.sR)].sort_values("R")
    s1 = np.sqrt(0.5 * (d.sR ** 2 + d.sT ** 2)).values
    lr = np.log(d.R.values)
    ls = np.log(s1)
    co = np.polyfit(lr, ls, 2)          # smooth quadratic in log-log

    def sig(R):
        x = np.clip(np.log(np.asarray(R, float)), lr.min() - 0.5, lr.max() + 0.5)
        return np.exp(np.polyval(co, x))

    mT = d.mT.values

    def vt(R):
        return np.interp(np.log(np.asarray(R, float)), lr, mT)
    return sig, vt


def field_disk_prob(xd, cells, r_out, r_in=0.0, err=0.03, nr=40, nth=48):
    """P(field star lies in the PM annulus r_in < |mu| < r_out), per cell (XD field mixture,
    weights renormalised within the cell, convolved with an isotropic error `err`)."""
    m, T, w = xd["m"], xd["T"], xd["w"]
    x, wx = np.polynomial.legendre.leggauss(nr)
    rr = r_in + (x + 1) / 2 * (r_out - r_in)
    wr = wx * (r_out - r_in) / 2 * rr
    th = (np.arange(nth) + 0.5) * 2 * np.pi / nth
    X = (rr[:, None] * np.cos(th)[None, :]).ravel()
    Y = (rr[:, None] * np.sin(th)[None, :]).ravel()
    W = (wr[:, None] * np.full(nth, 2 * np.pi / nth)[None, :]).ravel()
    pk = []
    for k in range(1, len(m)):
        a, b, d = T[k, 0, 0] + err ** 2, T[k, 0, 1], T[k, 1, 1] + err ** 2
        pk.append(np.sum(W * np.exp(g.logN2(X - m[k, 0], Y - m[k, 1], a, b, d))))
    pk = np.array(pk)
    out = {}
    for c in np.unique(cells):
        wf = w[int(c), 1:]
        wf = wf / max(wf.sum(), 1e-300)
        out[int(c)] = float(np.sum(wf * pk))
    return out


# ===================================================================== likelihoods
def _gc_logpdf(v, m, s, e2, h3, h4):
    """ln of a Gram-Charlier velocity distribution convolved with the errors.

    v velocities, m mean, s intrinsic dispersion, e2 error variances; h3 and h4 are the skewness and
    kurtosis terms. The bracket is clipped at 1e-4 because the series can turn negative in the wings.
    """
    S2 = s * s + e2
    S = np.sqrt(S2)
    W = (v - m) / S
    q = s / S
    He3 = W ** 3 - 3 * W
    He4 = W ** 4 - 6 * W ** 2 + 3
    br = 1 + h3 * q ** 3 * He3 / SQ6 + h4 * q ** 4 * He4 / SQ24
    return -0.5 * np.log(2 * np.pi * S2) - 0.5 * W * W + np.log(np.clip(br, 1e-4, None))


def _minimize(nll, x0, quick=False):
    """Minimise nll from x0 and return the solution with its covariance (inverse numerical Hessian).

    quick uses Powell instead of Nelder-Mead. If the member fraction (first parameter) ran to its limit,
    the other errors are computed with it held fixed.
    """
    if quick:
        r = optimize.minimize(nll, x0, method="Powell", options=dict(xtol=1e-4, ftol=1e-7, maxfev=3000))
    else:
        r = optimize.minimize(nll, x0, method="Nelder-Mead",
                              options=dict(maxiter=4000, maxfev=4000, xatol=1e-5, fatol=1e-4))
    r = optimize.minimize(nll, r.x, method="BFGS", options=dict(gtol=1e-3))
    x = r.x
    try:
        H = g._num_hessian(nll, x, 1e-3)
        cov = np.linalg.inv(H)
        if not np.all(np.isfinite(cov)) or np.any(np.diag(cov) < 0):
            raise np.linalg.LinAlgError
    except np.linalg.LinAlgError:
        cov = np.full((len(x), len(x)), np.nan)
        # usually the member fraction ran to ~1 (no field in the window): errors with it fixed
        try:
            H = g._num_hessian(lambda t: nll(np.r_[x[0], t]), x[1:], 1e-3)
            c = np.linalg.inv(H)
            if np.all(np.isfinite(c)) and np.all(np.diag(c) > 0):
                cov[1:, 1:] = c
                cov[0, 0] = 0.0
        except np.linalg.LinAlgError:
            pass
    return x, cov, r.fun


from scipy.special import gammaln  # noqa: E402
_GHX, _GHW = np.polynomial.hermite.hermgauss(12)


def gg_kurt(beta):
    """Excess kurtosis of the generalized Gaussian exp(-|v/a|^beta)."""
    return np.exp(gammaln(5 / beta) + gammaln(1 / beta) - 2 * gammaln(3 / beta)) - 3


def _gg_logpdf_conv(u, m, s, beta, e2):
    """log of [generalized Gaussian (dispersion s, shape beta) * N(0, e2)](u), by 12-point
    Gauss-Hermite quadrature over the error (accurate for e <~ s; we keep e < 0.7 sigma)."""
    la = np.log(s) + 0.5 * (gammaln(1 / beta) - gammaln(3 / beta))
    a = np.exp(la)
    lnorm = np.log(beta / 2) - la - gammaln(1 / beta)
    if np.all(e2 == 0):
        return lnorm - np.power(np.abs(u - m) / a, beta)
    v = (u - m)[:, None] + np.sqrt(2 * e2)[:, None] * _GHX[None, :]
    lf = lnorm - np.power(np.abs(v) / a, beta)
    mx = lf.max(1, keepdims=True)
    return mx[:, 0] + np.log(np.sum(_GHW[None, :] * np.exp(lf - mx), 1) / np.sqrt(np.pi))


def fit_gg(d, logPf, s0, init=None):
    """Windowed mixture with a generalized-Gaussian cluster component per axis (strictly
    positive PDF, one shape parameter per axis). Returns excess kurtosis of v_R and v_T."""
    vR, vT = d.muR.values, d.muT.values
    cRR, cTT = d.cRR.values, d.cTT.values
    lf = d.logLf.values - logPf
    mT0 = np.median(vT[np.abs(vT) < 3 * s0]) if np.any(np.abs(vT) < 3 * s0) else 0.0

    def nll(t):
        """-ln L: generalized-Gaussian cluster in v_R and v_T plus the field density."""
        eta = min(max(1 / (1 + np.exp(-t[0])), 1e-9), 1 - 1e-9)
        bR, bT = np.exp(t[5]), np.exp(t[6])
        if not (0.6 < bR < 12 and 0.6 < bT < 12):
            return 1e30
        lc = (_gg_logpdf_conv(vR, t[1], np.exp(t[3]), bR, cRR)
              + _gg_logpdf_conv(vT, t[2], np.exp(t[4]), bT, cTT))
        return -np.sum(np.logaddexp(np.log(eta) + lc, np.log1p(-eta) + lf))
    if init is not None:     # start from the Gaussian solution (eta, mR, mT, sR, sT)
        eta = min(max(init["eta"], 1e-4), 1 - 1e-4)
        x0 = np.r_[np.log(eta / (1 - eta)), init["mR"], init["mT"], np.log(init["sR"]), np.log(init["sT"]),
                   np.log(2.0), np.log(2.0)]
    else:
        x0 = np.r_[3.0, 0.0, mT0, np.log(s0), np.log(s0), np.log(2.0), np.log(2.0)]
    x, cov, fun = _minimize(nll, x0, quick=init is not None)
    se = np.sqrt(np.diag(cov))
    out = {}
    for comp, i in (("R", 5), ("T", 6)):
        b = np.exp(x[i])
        k = gg_kurt(b)
        dk = (gg_kurt(b * np.exp(1e-4)) - gg_kurt(b * np.exp(-1e-4))) / 2e-4    # dk/dln beta
        out[f"kgg{comp}"], out[f"e_kgg{comp}"], out[f"beta{comp}"] = k, abs(dk) * se[i], b
    out["sR_gg"], out["sT_gg"] = np.exp(x[3]), np.exp(x[4])
    return out


def moment_kurt(d, nboot=200, rng=None):
    """Error-corrected moment kurtosis of p_mem>0.5 stars (no field term; cross-check):
    m2 = <u^2> - <e^2>, m4 = <u^4> - 6 m2 <e^2> - 3 <e^4>  (per axis, about the mean)."""
    rng = rng or np.random.default_rng(2)
    dm = d[d.p_mem > 0.5]
    out = {}
    for comp, c in (("R", "cRR"), ("T", "cTT")):
        u = dm["mu" + comp].values
        e2 = dm[c].values

        def k(idx):
            """Excess kurtosis of the stars idx after removing the contribution of the errors."""
            uu = u[idx] - np.mean(u[idx])
            ee = e2[idx]
            m2 = np.mean(uu ** 2) - np.mean(ee)
            m4 = np.mean(uu ** 4) - 6 * m2 * np.mean(ee) - 3 * np.mean(ee ** 2)
            return m4 / m2 ** 2 - 3
        allidx = np.arange(len(u))
        bs = [k(rng.integers(0, len(u), len(u))) for _ in range(nboot)]
        out[f"kmom{comp}"], out[f"e_kmom{comp}"] = k(allidx), float(np.std(bs))
    return out


def fit_window(d, logPf, model="gc", fix_h3R=False, s0=None):
    """Windowed mixture fit. d: DataFrame of stars in the window, logPf: per-star log of the
    field probability of the window (renormalisation). model: 'gc' (Gram-Charlier, product of
    axes), 'gauss' (diag Gaussian) or 'tilt' (Gaussian with free R-T correlation)."""
    vR, vT = d.muR.values, d.muT.values
    cRR, cRT, cTT = d.cRR.values, d.cRT.values, d.cTT.values
    lf = d.logLf.values - logPf
    if s0 is None:
        s0 = max(np.sqrt(max(np.median(np.r_[vR, vT] ** 2) / 0.455 - np.median(cRR), 1e-4)), 0.01)

    def unpack(t):
        eta = 1 / (1 + np.exp(-t[0]))
        return eta, t[1], t[2], np.exp(t[3]), np.exp(t[4]), t[5:]

    def nll(t):
        """-ln L of the chosen cluster shape (plain, Gram-Charlier or tilted Gaussian) plus the field."""
        eta, mR, mT, sR, sT, ex = unpack(t)
        if model == "gc":
            h3R = 0.0 if fix_h3R else ex[0]
            if np.any(np.abs(ex) > 0.6):
                return 1e30
            lc = _gc_logpdf(vR, mR, sR, cRR, h3R, ex[1]) + _gc_logpdf(vT, mT, sT, cTT, ex[2], ex[3])
        elif model == "tilt":
            rho = np.tanh(ex[0])
            lc = g.logN2(vR - mR, vT - mT, cRR + sR * sR, cRT + rho * sR * sT, cTT + sT * sT)
        else:
            lc = g.logN2(vR - mR, vT - mT, cRR + sR * sR, cRT, cTT + sT * sT)
        eta = min(max(eta, 1e-9), 1 - 1e-9)
        return -np.sum(np.logaddexp(np.log(eta) + lc, np.log1p(-eta) + lf))

    nex = dict(gc=4, tilt=1, gauss=0)[model]
    mT0 = np.median(vT[np.abs(vT) < 3 * s0]) if np.any(np.abs(vT) < 3 * s0) else 0.0
    starts = [np.zeros(nex)]
    if model == "gc":
        starts += [np.array([0, -0.1, 0, -0.1]), np.array([0, 0.1, 0, 0.1])]
    best = None
    for ex0 in starts:
        x0 = np.r_[3.0, 0.0, mT0, np.log(s0), np.log(s0), ex0]
        res = _minimize(nll, x0)
        if best is None or res[2] < best[2]:
            best = res
    x, cov, fun = best
    eta, mR, mT, sR, sT, ex = unpack(x)
    se = np.sqrt(np.diag(cov))
    out = dict(n=len(d), eta=eta, n_mem=eta * len(d), mR=mR, e_mR=se[1], mT=mT, e_mT=se[2],
               sR=sR, e_sR=sR * se[3], sT=sT, e_sT=sT * se[4], nll=fun)
    if model == "gc":
        for i, k in enumerate(("h3R", "h4R", "h3T", "h4T")):
            out[k], out["e_" + k] = ex[i], se[5 + i]
        out["kR"], out["e_kR"] = SQ24 * ex[1], SQ24 * se[6]
        out["kT"], out["e_kT"] = SQ24 * ex[3], SQ24 * se[8]
    if model == "tilt":
        out["rho"] = np.tanh(ex[0])
        out["e_rho"] = (1 - out["rho"] ** 2) * se[5]
    return out


def fit_naive(d):
    """Gram-Charlier fit to p_mem > 0.5 stars only (no field term): the 'Gaussian
    membership' approach that the robust fit is compared with."""
    vR, vT, cRR, cTT = d.muR.values, d.muT.values, d.cRR.values, d.cTT.values
    s0 = max(np.sqrt(max(np.median(np.r_[vR, vT] ** 2) / 0.455 - np.median(cRR), 1e-4)), 0.01)

    def nll(t):
        """-ln L of the Gram-Charlier shape alone: no field component."""
        if np.any(np.abs(t[4:]) > 0.6):
            return 1e30
        return -np.sum(_gc_logpdf(vR, t[0], np.exp(t[2]), cRR, t[4], t[5])
                       + _gc_logpdf(vT, t[1], np.exp(t[3]), cTT, t[6], t[7]))
    x, cov, _ = _minimize(nll, np.r_[0, np.median(vT), np.log(s0), np.log(s0), 0, 0, 0, 0])
    se = np.sqrt(np.diag(cov))
    return dict(kR=SQ24 * x[5], e_kR=SQ24 * se[5], kT=SQ24 * x[7], e_kT=SQ24 * se[7],
                sR=np.exp(x[2]), sT=np.exp(x[3]))


# ===================================================================== geometry helpers
def plummer_phi(R_pc, p):
    a = p["rhm_pc"] / 1.305
    return -G_PC * p["mass"] / np.sqrt(R_pc ** 2 + a ** 2)


def radec_vec(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def directions(p):
    """Sky PAs (deg, N through E) at the cluster of: the Galactic centre, the cluster's
    Galactocentric velocity (orbit direction) and the Galactic plane (b=const line)."""
    n = radec_vec(p["ra0"], p["dec0"])
    ea = np.array([-np.sin(np.deg2rad(p["ra0"])), np.cos(np.deg2rad(p["ra0"])), 0.0])
    ed = np.cross(n, ea)
    xg = radec_vec(266.40499, -28.93617)          # l=0, b=0
    zg = radec_vec(192.85948, 27.12825)           # NGP
    zg = zg - xg * (xg @ zg)
    zg /= np.linalg.norm(zg)
    yg = np.cross(zg, xg)
    R0 = 8.2
    rgc = R0 * xg - p["D"] * n
    pa = lambda v: float(np.rad2deg(np.arctan2(v @ ea, v @ ed)) % 360)
    vsun = 11.1 * xg + (12.24 + 233.4) * yg + 7.25 * zg
    vhel = p["rv0"] * n + g.K_PM * p["D"] * (p["pmra0"] * ea + p["pmdec0"] * ed)
    vgal = vhel + vsun
    vsky = np.hypot(vgal @ ea, vgal @ ed)
    return dict(PA_GC=pa(rgc), PA_orbit=pa(vgal), PA_NGP=pa(zg), v_sky_gal=float(vsky),
                v_los_gal=float(vgal @ n))


def harmonic_fit(pa_deg, y, ey):
    """y = a0 + a1 cos PA + b1 sin PA + a2 cos 2PA + b2 sin 2PA (weighted LSQ).
    Returns amplitudes, phases (PA of maximum: m=1 mod 360, m=2 mod 180) and chi2 of each."""
    t = np.deg2rad(pa_deg)
    A = np.c_[np.ones_like(t), np.cos(t), np.sin(t), np.cos(2 * t), np.sin(2 * t)]
    W = 1 / ey ** 2
    M = A.T @ (A * W[:, None])
    cov = np.linalg.inv(M)
    c = cov @ (A.T @ (W * y))
    out = dict(a0=c[0])
    for m, (i, j) in ((1, (1, 2)), (2, (3, 4))):
        amp = np.hypot(c[i], c[j])
        cc = cov[np.ix_([i, j], [i, j])]
        chi2 = float(c[[i, j]] @ np.linalg.solve(cc, c[[i, j]]))
        out[f"A{m}"] = amp
        out[f"PA{m}"] = float(np.rad2deg(np.arctan2(c[j], c[i])) / m % (360 / m))
        out[f"chi2_{m}"] = chi2
        out[f"p_{m}"] = float(np.exp(-chi2 / 2))     # chi2 with 2 dof
    out["chi2_red_res"] = float(np.sum(W * (y - A @ c) ** 2) / max(len(y) - 5, 1))
    return out


def shape_tensor(x, y, w=None):
    """Axis ratio and PA of the major axis from the p-weighted second moments of unit vectors."""
    R = np.hypot(x, y)
    ux, uy = x / R, y / R
    w = np.ones_like(x) if w is None else w
    Ixx, Iyy, Ixy = (np.sum(w * ux * ux), np.sum(w * uy * uy), np.sum(w * ux * uy))
    s = w.sum()
    e1 = (Iyy - Ixx) / s     # cos 2PA component (PA from north)
    e2 = 2 * Ixy / s         # sin 2PA component
    dist = np.hypot(e1, e2)
    neff = s ** 2 / np.sum(w ** 2)
    pa = np.rad2deg(0.5 * np.arctan2(e2, e1)) % 180
    return dict(distortion=dist, e_dist=np.sqrt(2 / neff), PA=pa, eps=2 * dist / (1 + dist), neff=neff)


# ===================================================================== per-cluster analysis
def radial_bins(K, p, nper_min=1500, nb_max=7, rmax=None):
    """Edges [arcmin] of up to nb_max rings with equal numbers of members (at least nper_min each),
    starting at Gaia's crowding limit; None if there are too few members.
    """
    mem = K[(K.p_mem > 0.5) & (K.R >= p["R_gmin"])]
    if rmax is not None:
        mem = mem[mem.R < rmax]
    n = len(mem)
    if n < nper_min:
        return None
    nb = int(min(nb_max, max(1, n // nper_min)))
    e = np.quantile(mem.R, np.linspace(0, 1, nb + 1))
    e[0] = p["R_gmin"]
    e[-1] = e[-1] * 1.0001
    return e


def window_sample(K, r0, r1, sig, sigf=None, vtf=None, ecut_fac=0.7, nsig=6.0):
    """Stars in the annulus with small errors, inside the PM window. If sigf/vtf are given,
    each star's PM is rescaled to the bin's median radius, mu' = f (mu - <v_T>(R_i) e_T) +
    <v_T>(R_m) e_T with f = sigma(R_m)/sigma(R_i), so that the sigma and rotation gradients
    across the bin do not masquerade as (positive) kurtosis. The field term is unchanged to
    first order (the field PDF is flat on the scale of the window, see fit_window)."""
    a = K[(K.R >= r0) & (K.R < r1)].copy()
    ecut = max(ecut_fac * sig, 0.03)
    a = a[a.e1 < ecut].copy()
    if sigf is not None:
        Rm = float(np.median(a.R[a.p_mem > 0.5])) if (a.p_mem > 0.5).sum() else np.sqrt(r0 * r1)
        f = sigf(Rm) / sigf(a.R.values)
        a["muR"] = f * a.muR
        a["muT"] = f * (a.muT - vtf(a.R.values)) + vtf(Rm)
        a["cRR"], a["cRT"], a["cTT"] = a.cRR * f * f, a.cRT * f * f, a.cTT * f * f
        a["mu"] = np.hypot(a.muR, a.muT)
    mu_w = nsig * np.hypot(sig, ecut)
    return a[a.mu < mu_w].copy(), mu_w, ecut


def analyse_shape(name, p, K, xd, sigf, vtf, err_label="1.0", full=True):
    """Shape of the proper-motion distribution, ring by ring: excess kurtosis, skewness h3 and tilt.

    Rings inside 0.6 r_t hold equal numbers; beyond it two log-spaced rings are added ("outer"). With
    full=True the test variants are run too: no field term ("naive") and bright stars only.
    """
    rows = []
    edges = radial_bins(K, p, rmax=0.6 * p["rt_arcmin"])
    if edges is None:
        return pd.DataFrame()
    edges = list(edges)
    rmax = K.R.max()
    if rmax > 0.6 * p["rt_arcmin"] * 1.3:          # outskirts beyond 0.6 r_t: 2 log bins
        edges_out = list(np.geomspace(0.6 * p["rt_arcmin"], rmax, 3))
    else:
        edges_out = []
    pairs = list(zip(edges[:-1], edges[1:])) + list(zip(edges_out[:-1], edges_out[1:]))
    for r0, r1 in pairs:
        Rm = np.sqrt(r0 * r1)
        sig = float(sigf(Rm))
        d, mu_w, ecut = window_sample(K, r0, r1, sig, sigf, vtf)
        if len(d) < 300 or (d.p_mem > 0.5).sum() < 200:
            continue
        pf = field_disk_prob(xd, d.cell.values, mu_w, err=float(np.median(d.e1)))
        logPf = np.log(np.array([pf[int(c)] for c in d.cell.values]))
        gs = fit_window(d, logPf, "gauss", s0=sig)
        o = dict(n=gs["n"], eta=gs["eta"], n_mem=gs["n_mem"])
        o.update(sR_g=gs["sR"], sT_g=gs["sT"], mT_g=gs["mT"], e_mT_g=gs["e_mT"], mR_g=gs["mR"],
                 e_mR_g=gs["e_mR"], n_mem_g=gs["n_mem"])
        o.update(fit_gg(d, logPf, sig, init=gs))
        o.update(moment_kurt(d))
        o["outer"] = bool(r0 >= 0.6 * p["rt_arcmin"] * 0.999)
        o.update(r0=r0, r1=r1, R=float(np.median(d.R[d.p_mem > 0.5])), mu_w=mu_w, ecut=ecut,
                 err_scale=err_label)
        if full:
            oc = fit_window(d, logPf, "gc", s0=sig)
            o.update({k: oc[k] for k in ("h3R", "e_h3R", "h4R", "e_h4R", "h3T", "e_h3T", "h4T", "e_h4T",
                                         "kR", "e_kR", "kT", "e_kT")})
            t = fit_window(d, logPf, "tilt", s0=sig)
            o.update(rho=t["rho"], e_rho=t["e_rho"])
            dn = d[d.p_mem > 0.5]
            nv = fit_naive(dn)
            o.update(kR_naive=nv["kR"], e_kR_naive=nv["e_kR"], kT_naive=nv["kT"], e_kT_naive=nv["e_kT"])
            # naive generalized Gaussian: p_mem > 0.5 only, no field term
            dn2 = dn.assign(logLf=-1e4)
            gn = fit_gg(dn2, np.zeros(len(dn2)), sig, init=gs)
            o.update(kggR_naive=gn["kggR"], e_kggR_naive=gn["e_kggR"], kggT_naive=gn["kggT"],
                     e_kggT_naive=gn["e_kggT"])
            # bright-only (G < 18)
            mb = (d.phot_g_mean_mag < 18).values
            db = d[mb]
            if (db.p_mem > 0.5).sum() > 400:
                gb = fit_gg(db, logPf[mb], sig, init=gs)
                o.update(kggR_bright=gb["kggR"], e_kggR_bright=gb["e_kggR"], kggT_bright=gb["kggT"],
                         e_kggT_bright=gb["e_kggT"])
        print(f"  {name} e{err_label} R={o['R']:.2f}' n_mem={o['n_mem']:.0f} GG kR={o['kggR']:+.2f}±{o['e_kggR']:.2f} "
              f"kT={o['kggT']:+.2f}±{o['e_kggT']:.2f} | mom kR={o['kmomR']:+.2f}±{o['e_kmomR']:.2f} "
              f"kT={o['kmomT']:+.2f}±{o['e_kmomT']:.2f}" + (f" | GC kR={o['kR']:+.2f} kT={o['kT']:+.2f} h3T={o['h3T']:+.3f} "
              f"rho={o['rho']:+.3f}±{o['e_rho']:.3f} naiveGG kR={o['kggR_naive']:+.2f} kT={o['kggT_naive']:+.2f}" if full else ""),
              flush=True)
        rows.append(o)
    df = pd.DataFrame(rows)
    if len(df):
        df["R_rh"] = df.R / p["rhl_arcmin"]
        df["R_rt"] = df.R / p["rt_arcmin"]
    return df


def analyse_tail(name, p, K, xd, sigf, vtf, err_scales=(1.0, 1.3), rng=None):
    """High-velocity stars relative to the escape speed. Lower-bound energy per star:
    E_min = v_pm^2/2 + Phi(R) <= E (since r >= R, Phi increasing, v_3D >= v_pm).
    Two thresholds: E_J = -1.5 G M / r_t (critical/Jacobi energy) and E = 0 (no tide)."""
    rng = rng or np.random.default_rng(1)
    kv = p["kms_per_masyr"]
    rows = []
    rmax = K.R.max()
    e_in = radial_bins(K, p, nper_min=1000, nb_max=6, rmax=0.6 * p["rt_arcmin"])
    if e_in is None:
        return pd.DataFrame()
    edges = list(e_in)
    if rmax > 0.6 * p["rt_arcmin"] * 1.2:
        edges += list(np.geomspace(0.6 * p["rt_arcmin"], rmax, 4)[1:])
    EJ = -1.5 * G_PC * p["mass"] / p["rt_pc"]
    for r0, r1 in zip(edges[:-1], edges[1:]):
        a = K[(K.R >= r0) & (K.R < r1)]
        Rm = float(np.sqrt(r0 * r1))
        sig = float(sigf(Rm))
        ecut = max(0.7 * sig, 0.03)
        a = a[a.e1 < ecut].copy()
        if len(a) < 100:
            continue
        Rpc = a.R.values * p["pc_per_arcmin"]
        phi = plummer_phi(Rpc, p)
        v = np.hypot(a.muR.values, a.muT.values - vtf(a.R.values)) * kv   # about the rotation
        a["Emin"] = 0.5 * v ** 2 + phi
        vJ = np.sqrt(np.clip(2 * (EJ - phi), 0, None))
        v0 = np.sqrt(-2 * phi)
        # PM thresholds (mas/yr), at the bin's median radius
        phim = float(plummer_phi(Rm * p["pc_per_arcmin"], p))
        vJm = np.sqrt(max(2 * (EJ - phim), 0)) / kv
        v0m = np.sqrt(-2 * phim) / kv
        # core window (members) and a field sideband for the local field normalisation
        stot = np.hypot(sig, ecut)
        mu_c = 3.5 * stot
        sb0, sb1 = max(8 * stot, 1.6 * v0m, 0.8), max(8 * stot, 1.6 * v0m, 0.8) + 1.5
        cells = a.cell.values
        def fprob(r_out, r_in=0.0):
            pf = field_disk_prob(xd, cells, r_out, r_in, err=float(np.median(a.e1)))
            return np.mean([pf[int(c)] for c in cells])
        n_sb = int(((a.mu >= sb0) & (a.mu < sb1)).sum())
        P_sb = fprob(sb1, sb0)
        n_field_tot = n_sb / max(P_sb, 1e-12)
        n_core = int((a.mu < mu_c).sum())
        n_mem = n_core - n_field_tot * fprob(mu_c)
        row = dict(r0=r0, r1=r1, R=Rm, n=len(a), n_mem=n_mem, n_sb=n_sb, sig=sig, vJ_masyr=vJm,
                   v0_masyr=v0m, vJ_over_sig=vJm / sig if sig > 0 else np.nan, v0_over_sig=v0m / sig)
        # windows in PM: J (above critical energy but bound to infinity), U (unbound, E_min > 0)
        mu_rel = np.hypot(a.muR.values, a.muT.values - vtf(a.R.values))
        for lab, thr, top in (("J", vJm, v0m), ("U", v0m, max(1.6 * v0m, v0m + 4 * stot))):
            if thr <= 0 or top <= thr * 1.0001:
                row.update({f"N_{lab}": np.nan, f"Nf_{lab}": np.nan})
                continue
            # star-by-star energy threshold for J; radius-scaled for U
            if lab == "J":
                sel = (a.Emin.values > EJ) & (a.Emin.values <= 0)
            else:
                sel = (a.Emin.values > 0) & (mu_rel < top)
            nobs = int(sel.sum())
            nf = n_field_tot * fprob(top, thr)
            row.update({f"N_{lab}": nobs, f"Nf_{lab}": nf})
            for es in err_scales:
                # Gaussian expectation (deconvolved sigma, resampled errors) by Monte Carlo
                nmc = 40000
                idx = rng.integers(0, len(a), nmc)
                Rs = a.R.values[idx]
                sR = sT = sigf(Rs)
                ex = rng.standard_normal(nmc) * np.sqrt(a.cRR.values[idx]) * es
                ey = rng.standard_normal(nmc) * np.sqrt(a.cTT.values[idx]) * es
                vr = rng.standard_normal(nmc) * sR + ex
                vt = rng.standard_normal(nmc) * sT + ey
                ph = plummer_phi(Rs * p["pc_per_arcmin"], p)
                E = 0.5 * (np.hypot(vr, vt) * kv) ** 2 + ph
                if lab == "J":
                    fr = np.mean((E > EJ) & (E <= 0))
                else:
                    fr = np.mean(E > 0)
                row[f"Ng_{lab}_e{es}"] = fr * n_mem
        rows.append(row)
    df = pd.DataFrame(rows)
    if len(df):
        df["R_rh"] = df.R / p["rhl_arcmin"]
        df["R_rt"] = df.R / p["rt_arcmin"]
        for lab in ("J", "U"):
            df[f"exc_{lab}"] = df[f"N_{lab}"] - df[f"Nf_{lab}"]
            df[f"e_exc_{lab}"] = np.sqrt(df[f"N_{lab}"] + df[f"Nf_{lab}"] * 0.1 ** 2 * df[f"Nf_{lab}"])
            df[f"frac_{lab}"] = df[f"exc_{lab}"] / df.n_mem
    print(df[["R_rt", "n_mem", "vJ_over_sig", "v0_over_sig", "N_J", "Nf_J", "Ng_J_e1.0", "Ng_J_e1.3",
              "N_U", "Nf_U", "Ng_U_e1.0"]].round(2).to_string(index=False), flush=True)
    return df


def turnoff(G, K, dm=None):
    """Empirical turn-off G magnitude and colour from members: the bluest median colour among
    0.2-mag bins with DM + 2.5 < G < DM + 6 (excludes the horizontal branch at M_G ~ 0.5 and
    allows A_G up to ~1.5)."""
    m = K[(K.p_mem > 0.9) & np.isfinite(K.bp_rp)]
    lo, hi = (13, 19.01) if dm is None else (dm + 2.5, min(dm + 6.0, 19.01))
    bins = np.arange(lo, hi, 0.2)
    med = []
    for b0, b1 in zip(bins[:-1], bins[1:]):
        s = m[(m.phot_g_mean_mag >= b0) & (m.phot_g_mean_mag < b1)]
        med.append(np.median(s.bp_rp) if len(s) > 30 else np.nan)
    med = np.array(med)
    if np.all(~np.isfinite(med)):
        return np.nan, np.nan
    i = int(np.nanargmin(med))
    return 0.5 * (bins[i] + bins[i + 1]), float(med[i])


def analyse_mass(name, p, K, prof, err_scales=(1.0, 1.3)):
    """sigma per magnitude class relative to a smooth all-star reference profile: each star's
    PM is divided by sigma_ref(R) (and <v_T>(R) removed), so radial-distribution differences
    between classes cancel. Masses relative to the turn-off (m_TO = 0.85)."""
    from gcdf.massfunction import mass_from_absmag
    sigf, vtf = sigma_ref(prof, p)
    GTO, cTO = turnoff(None, K, dm=5 * np.log10(p["D"] * 100))
    if not np.isfinite(GTO):
        return pd.DataFrame(), {}
    Gm = K.phot_g_mean_mag.values
    col = K.bp_rp.values
    cls = np.full(len(K), "", object)
    cls[(Gm < GTO - 1.5)] = "giants"
    cls[(Gm >= GTO - 1.5) & (Gm < GTO + 0.5)] = "SGB/TO"
    cls[(Gm >= GTO + 0.5) & (Gm < GTO + 1.5)] = "MS1"
    cls[(Gm >= GTO + 1.5)] = "MS2"
    bss = (Gm > GTO - 2.5) & (Gm < GTO - 0.4) & (col < cTO - 0.12) & (col > cTO - 0.8)
    cls_bss = np.where(bss, "BSS", "")
    K = K.assign(cls=cls, bss=cls_bss)
    mass = np.where(Gm < GTO, 0.85, mass_from_absmag(Gm - GTO + 4.0, 0.85))
    K["mass"] = mass
    rt = p["rt_arcmin"]
    rh = p["rhl_arcmin"]
    zones = [(p["R_gmin"], max(3 * rh, p["R_gmin"] * 1.5)), (max(3 * rh, p["R_gmin"] * 1.5), 0.5 * rt)]
    rows = []
    for es in err_scales:
        for zi, (z0, z1) in enumerate(zones):
            a = K[(K.R >= z0) & (K.R < z1)]
            sR = sigf(a.R.values)
            u_R = a.muR.values / sR
            u_T = (a.muT.values - vtf(a.R.values)) / sR
            k2 = es ** 2
            cRR = (a.cRR.values - FLOOR ** 2) * k2 + FLOOR ** 2
            cTT = (a.cTT.values - FLOOR ** 2) * k2 + FLOOR ** 2
            cRT = a.cRT.values * k2
            lf = a.logLf.values + 2 * np.log(sR)
            groups = [("giants", a.cls == "giants"), ("giants_b", (a.cls == "giants") & (a.phot_g_mean_mag < GTO - 2.75)),
                      ("giants_f", (a.cls == "giants") & (a.phot_g_mean_mag >= GTO - 2.75)),
                      ("SGB/TO", a.cls == "SGB/TO"), ("MS1", a.cls == "MS1"), ("MS2", a.cls == "MS2"),
                      ("BSS", a.bss == "BSS")]
            for lab, sel in groups:
                sel = sel.values
                nm = int((a.p_mem.values[sel] > 0.5).sum())
                if nm < (30 if lab == "BSS" else 150):
                    continue
                f = g.fit_pm_bin(u_R[sel], u_T[sel], cRR[sel] / sR[sel] ** 2, cRT[sel] / sR[sel] ** 2,
                                 cTT[sel] / sR[sel] ** 2, logLf=lf[sel], eta0=float(np.mean(a.p_mem.values[sel])),
                                 w_init=a.p_mem.values[sel])
                k = np.sqrt(0.5 * (f["sR"] ** 2 + f["sT"] ** 2))
                ek = np.sqrt((f["sR"] * f["e_sR"]) ** 2 + (f["sT"] * f["e_sT"]) ** 2) / (2 * k)
                w = a.p_mem.values[sel]
                rows.append(dict(zone=zi, z0=z0, z1=z1, err_scale=es, cls=lab, n_mem=nm, k=k, e_k=ek,
                                 m=float(np.sum(w * a.mass.values[sel]) / w.sum()),
                                 G=float(np.median(a.phot_g_mean_mag.values[sel][w > 0.5])),
                                 med_err_rel=float(np.median(np.sqrt(cRR[sel][w > 0.5]) / sR[sel][w > 0.5])),
                                 R_med_rh=float(np.median(a.R.values[sel][w > 0.5]) / rh)))
    df = pd.DataFrame(rows)
    info = dict(G_TO=GTO, col_TO=cTO)
    # equipartition exponent from the main classes (not BSS / split giants)
    for es in err_scales:
        for zi in (0, 1):
            d = df[(df.err_scale == es) & (df.zone == zi) & df.cls.isin(["giants", "SGB/TO", "MS1", "MS2"])]
            if len(d) >= 2 and d.m.max() / d.m.min() > 1.03:
                x = np.log(d.m.values)
                y = np.log(d.k.values)
                w = (d.k.values / d.e_k.values) ** 2
                A = np.c_[np.ones_like(x), x]
                cov = np.linalg.inv(A.T @ (A * w[:, None]))
                c = cov @ (A.T @ (w * y))
                info[f"eta_z{zi}_e{es}"] = (float(-c[1]), float(np.sqrt(cov[1, 1])))
    print(df.round(3).to_string(index=False), info, flush=True)
    return df, info


def analyse_pa(name, p, K, xd, sigf, vtf):
    """Dispersion, mean v_T and member counts vs position angle in two radial zones."""
    rh, rt = p["rhl_arcmin"], p["rt_arcmin"]
    r_lo = p["R_gmin"]
    zones = [(r_lo, max(3 * rh, 1.5 * r_lo)), (max(3 * rh, 1.5 * r_lo), 0.6 * rt)]
    res = {}
    rows = []
    for zi, (z0, z1) in enumerate(zones):
        a = K[(K.R >= z0) & (K.R < z1)]
        Rm = np.sqrt(z0 * z1)
        ecut = max(0.7 * float(sigf(Rm)), 0.03)
        a = a[a.e1 < ecut]
        if (a.p_mem > 0.5).sum() < 800:
            continue
        sR = sigf(a.R.values)
        u_R, u_T = a.muR.values / sR, (a.muT.values - vtf(a.R.values)) / sR
        lf = a.logLf.values + 2 * np.log(sR)
        sec = np.floor(a.PA.values / 45).astype(int) % 8
        for s in range(8):
            m = sec == s
            f = g.fit_pm_bin(u_R[m], u_T[m], a.cRR.values[m] / sR[m] ** 2, a.cRT.values[m] / sR[m] ** 2,
                             a.cTT.values[m] / sR[m] ** 2, logLf=lf[m], eta0=float(np.mean(a.p_mem.values[m])),
                             w_init=a.p_mem.values[m])
            k = np.sqrt(0.5 * (f["sR"] ** 2 + f["sT"] ** 2))
            ek = np.sqrt((f["sR"] * f["e_sR"]) ** 2 + (f["sT"] * f["e_sT"]) ** 2) / (2 * k)
            rows.append(dict(zone=zi, sector=s, PA=22.5 + 45 * s, k=k, e_k=ek, kR=f["sR"], e_kR=f["e_sR"],
                             kT=f["sT"], e_kT=f["e_sT"], mT=f["mT"], e_mT=f["e_mT"], mR=f["mR"], e_mR=f["e_mR"],
                             n_mem=f["eta"] * f["n"], e_n=max(np.sqrt(f["eta"] * f["n"]), f["e_eta"] * f["n"])))
        d = pd.DataFrame([r for r in rows if r["zone"] == zi])
        hk = harmonic_fit(d.PA.values, d.k.values, d.e_k.values)
        hR = harmonic_fit(d.PA.values, d.kR.values, d.e_kR.values)
        hT = harmonic_fit(d.PA.values, d.kT.values, d.e_kT.values)
        # counts: unbinned shape tensor of members vs field stars (scan-pattern null test)
        mem = a[a.p_mem > 0.5]
        fld = K[(K.R >= z0) & (K.R < z1) & (K.p_mem < 0.01)]
        st_m = shape_tensor(mem.x.values, mem.y.values)
        st_mb = shape_tensor(mem.x.values[mem.phot_g_mean_mag < 18], mem.y.values[mem.phot_g_mean_mag < 18])
        st_f = shape_tensor(fld.x.values, fld.y.values) if len(fld) > 200 else {}
        # kinematic m=1 of the rotation (mean v_T vs PA) -> lopsidedness
        hv = harmonic_fit(d.PA.values, d.mT.values, d.e_mT.values)
        res[zi] = dict(z0=z0, z1=z1, z0_rh=z0 / rh, z1_rh=z1 / rh, sig=hk, sigR=hR, sigT=hT, vT=hv,
                       counts=st_m, counts_bright=st_mb, field=st_f, n_mem=int(len(mem)))
        print(f"  {name} zone {zi}: sigma m2 A={hk['A2']:.3f} PA={hk['PA2']:.0f} p={hk['p_2']:.2g}; "
              f"m1 A={hk['A1']:.3f} p={hk['p_1']:.2g}; counts eps={st_m['eps']:.3f}±{st_m['e_dist']*2:.3f} "
              f"PA={st_m['PA']:.0f}; field eps={st_f.get('eps', np.nan):.3f} PA={st_f.get('PA', np.nan):.0f}",
              flush=True)
    return pd.DataFrame(rows), res


def analyse_density(name, p, K, xd, sigf):
    """Member surface density from the core-window excess over the locally normalised field."""
    rmax = K.R.max()
    edges = np.geomspace(max(p["R_gmin"], 0.3 * p["rhl_arcmin"]), rmax, 16)
    rows = []
    for r0, r1 in zip(edges[:-1], edges[1:]):
        a = K[(K.R >= r0) & (K.R < r1) & (K.phot_g_mean_mag < 19)]
        if len(a) < 30:
            continue
        Rm = np.sqrt(r0 * r1)
        sig = float(sigf(Rm))
        stot = np.hypot(sig, float(np.median(a.e1)))
        mu_c = 3.0 * stot
        sb0, sb1 = max(6 * stot, 0.6), max(6 * stot, 0.6) + 1.5
        cells = a.cell.values
        err = float(np.median(a.e1))
        pc = field_disk_prob(xd, cells, mu_c, err=err)
        ps = field_disk_prob(xd, cells, sb1, sb0, err=err)
        Pc = np.mean([pc[int(c)] for c in cells])
        Ps = np.mean([ps[int(c)] for c in cells])
        n_sb = int(((a.mu >= sb0) & (a.mu < sb1)).sum())
        n_core = int((a.mu < mu_c).sum())
        nf = n_sb / max(Ps, 1e-12) * Pc
        # fraction of a Gaussian (with mean error) inside 3 sigma_tot in 2D: 1 - exp(-4.5)
        nm = (n_core - nf) / (1 - np.exp(-4.5))
        enm = np.sqrt(n_core + nf * (1 + 0.1 ** 2 * nf)) / (1 - np.exp(-4.5))
        area = np.pi * (r1 ** 2 - r0 ** 2)
        rows.append(dict(r0=r0, r1=r1, R=Rm, n_core=n_core, n_field_exp=nf, n_mem=nm, e_n_mem=enm,
                         Sigma=nm / area, e_Sigma=enm / area, n_pmem=float(a.p_mem[a.p_mem > 0.5].size) / area))
    df = pd.DataFrame(rows)
    if len(df):
        df["R_rh"] = df.R / p["rhl_arcmin"]
        df["R_rt"] = df.R / p["rt_arcmin"]
    return df


def analyse_pops(name, p, K, prof):
    """Kinematics of the blue vs red half of the red-giant branch at fixed magnitude (colour
    residual from a ridge line). In clusters with multiple populations / metallicity spreads
    the halves differ in composition. Velocities are normalised by sigma_ref(R) with <v_T>(R)
    removed for sigma; the rotation is measured separately as <v_T>/sigma_ref."""
    sigf, vtf = sigma_ref(prof, p)
    GTO, cTO = turnoff(None, K, dm=5 * np.log10(p["D"] * 100))
    a = K[(K.R >= p["R_gmin"]) & (K.R < 0.5 * p["rt_arcmin"]) & np.isfinite(K.bp_rp)
          & (K.phot_g_mean_mag < GTO - 1.0) & (K.phot_g_mean_mag > GTO - 6.0)].copy()
    m = a[(a.p_mem > 0.9)]
    # RGB ridge: iterative 3rd-order polynomial colour(G), clipping the HB/AGB/blue stragglers
    sel = np.ones(len(m), bool)
    for _ in range(5):
        c = np.polyfit(m.phot_g_mean_mag[sel], m.bp_rp[sel], 3)
        res = m.bp_rp - np.polyval(c, m.phot_g_mean_mag)
        mad = 1.4826 * np.median(np.abs(res[sel]))
        sel = np.abs(res) < 3 * mad
    a["res"] = a.bp_rp - np.polyval(c, a.phot_g_mean_mag)
    a = a[np.abs(a.res) < 3 * mad]
    rows = []
    sR = sigf(a.R.values)
    for lab, ss in (("blue", a.res.values < 0), ("red", a.res.values >= 0)):
        b = a[ss]
        s_ = sR[ss]
        nm = int((b.p_mem > 0.5).sum())
        if nm < 150:
            continue
        uR, uT = b.muR.values / s_, (b.muT.values - vtf(b.R.values)) / s_
        cRR, cRT, cTT = b.cRR.values / s_ ** 2, b.cRT.values / s_ ** 2, b.cTT.values / s_ ** 2
        f = g.fit_pm_bin(uR, uT, cRR, cRT, cTT, logLf=b.logLf.values + 2 * np.log(s_),
                         eta0=float(b.p_mem.mean()), w_init=b.p_mem.values)
        # rotation: mean of mu_T / sigma_ref (not rotation-subtracted)
        fr = g.fit_pm_bin(b.muR.values / s_, b.muT.values / s_, cRR, cRT, cTT,
                          logLf=b.logLf.values + 2 * np.log(s_), eta0=float(b.p_mem.mean()),
                          w_init=b.p_mem.values)
        w = b.p_mem.values
        rows.append(dict(pop=lab, n_mem=nm, kR=f["sR"], e_kR=f["e_sR"], kT=f["sT"], e_kT=f["e_sT"],
                         ratio=f["ratio"], e_ratio=f["e_ratio"], vrot=fr["mT"], e_vrot=fr["e_mT"],
                         R_med_rh=float(np.median(b.R[w > 0.5]) / p["rhl_arcmin"]),
                         res_med=float(np.median(b.res[w > 0.5])), mad=float(mad)))
    df = pd.DataFrame(rows)
    print(name, df.round(3).to_string(index=False), flush=True)
    return df


def run_cluster(name):
    """Run every analysis of one cluster (shape, tail, mass, position angle, density, ...) and write
    figures/gaia_qual/<cluster>_*.csv and <cluster>_result.json.
    """
    print(f"===== {name}", flush=True)
    p, G, K, xd, prof = load(name)
    sigf, vtf = sigma_ref(prof, p)
    res = dict(name=name, D=p["D"], rh=p["rhl_arcmin"], rt=p["rt_arcmin"], R_gmin=p["R_gmin"],
               sig0=p["sig0"], mass=p["mass"], kv=p["kms_per_masyr"])
    res["dirs"] = directions(p)
    los = p["summ"].get("los_rotation_all", {})
    res["los_rot"] = dict(A=los.get("A"), e_A=los.get("e_A"), PA0=los.get("PA0"), e_PA0=los.get("e_PA0"))
    res["ell_survey"] = p["summ"].get("ellipticity")
    sh = analyse_shape(name, p, K, xd, sigf, vtf)
    if len(sh):
        _, _, K13, _, _ = load(name, err_scale=1.3)
        sh13 = analyse_shape(name, p, K13, xd, sigf, vtf, err_label="1.3", full=False)
        sh = pd.concat([sh, sh13], ignore_index=True)
    g.save_csv(sh, os.path.join(OUT, f"{name}_shape.csv"))
    tl = analyse_tail(name, p, K, xd, sigf, vtf)
    g.save_csv(tl, os.path.join(OUT, f"{name}_tail.csv"))
    ms, info = analyse_mass(name, p, K, prof)
    g.save_csv(ms, os.path.join(OUT, f"{name}_mass.csv"))
    res["mass_info"] = info
    pa, pares = analyse_pa(name, p, K, xd, sigf, vtf)
    g.save_csv(pa, os.path.join(OUT, f"{name}_pa.csv"))
    res["pa"] = pares
    g.save_csv(analyse_pops(name, p, K, prof), os.path.join(OUT, f"{name}_pops.csv"))
    de = analyse_density(name, p, K, xd, sigf)
    g.save_csv(de, os.path.join(OUT, f"{name}_density.csv"))
    json.dump(res, open(os.path.join(OUT, f"{name}_result.json"), "w"), indent=1, default=float)
    return res


# ===================================================================== reference models
def model_refs():
    """Projected kurtosis (Gram-Charlier ML, no errors) of v_R and v_T vs R/R_h for a few fixed
    reference models, from Monte Carlo samples (gcdf.sample)."""
    from gcdf.df import f1_lowered_isothermal, h_isotropic, h_michie, h_cuddeford_louis
    from gcdf.selfconsistent import solve_mode2, anisotropy_diagnostics
    from gcdf.sample import sample
    from gcdf.rotation import RotatingDF
    specs = [("King W0=5", f1_lowered_isothermal(1), h_isotropic(), 5.0, None),
             ("King W0=7", f1_lowered_isothermal(1), h_isotropic(), 7.0, None),
             ("King W0=9", f1_lowered_isothermal(1), h_isotropic(), 9.0, None),
             ("Michie W0=7 ra=8", f1_lowered_isothermal(1), h_michie(8.0), 7.0, None),
             ("Michie W0=7 ra=5", f1_lowered_isothermal(1), h_michie(5.0), 7.0, None),
             ("CL tangential W0=7", f1_lowered_isothermal(1), h_cuddeford_louis(3.0, -0.5), 7.0, None),
             ("Wilson-like g=2 W0=7", f1_lowered_isothermal(2), h_isotropic(), 7.0, None),
             ("rotating King W0=7 (face-on)", f1_lowered_isothermal(1), h_isotropic(), 7.0, 0.9)]
    rows = []
    for lab, f1, h, W0, kappa in specs:
        m = solve_mode2(f1, h, W0)
        if not m.truncated:
            print("   not truncated:", lab)
            continue
        rdf = None
        if kappa is not None:
            rdf = RotatingDF(m.df, kappa, L0=0.5 * m.r_half * 1.0)
        N = 400000
        s = sample(m.df, m.pot, N, 0.999 * m.r_t, rdf=rdf, seed=3)
        x, y = s["x"], s["y"]
        R = np.hypot(x, y)
        vR = (x * s["vx"] + y * s["vy"]) / R
        vT = (x * s["vy"] - y * s["vx"]) / R
        Rh = np.median(R)
        edges = np.r_[np.geomspace(0.1, 0.9 * m.r_t / Rh, 16)] * Rh
        an = anisotropy_diagnostics(m) if kappa is None else None
        for r0, r1 in zip(edges[:-1], edges[1:]):
            sel = (R >= r0) & (R < r1)
            if sel.sum() < 500:
                continue
            o = dict(model=lab, R_Rh=np.sqrt(r0 * r1) / Rh, R_rt=np.sqrt(r0 * r1) / m.r_t, n=int(sel.sum()),
                     rt_Rh=m.r_t / Rh)
            for comp, v in (("R", vR[sel]), ("T", vT[sel])):
                mu = v.mean()
                d = v - mu
                m2 = np.mean(d ** 2)
                o[f"k{comp}_mom"] = np.mean(d ** 4) / m2 ** 2 - 3
                o[f"s{comp}"] = np.sqrt(m2)
                o[f"m{comp}"] = mu
                # Gram-Charlier ML (same estimator as for the data, no errors)
                def nll(t, v=v):
                    """-ln L of the Gram-Charlier shape for error-free model velocities."""
                    if np.any(np.abs(t[2:]) > 0.6):
                        return 1e30
                    return -np.sum(_gc_logpdf(v, t[0], np.exp(t[1]), 0.0, t[2], t[3]))
                r = optimize.minimize(nll, [mu, np.log(np.sqrt(m2)), 0, 0], method="Nelder-Mead",
                                      options=dict(maxiter=3000, xatol=1e-6, fatol=1e-6))
                o[f"k{comp}"] = SQ24 * r.x[3]
                o[f"h3{comp}"] = r.x[2]
                # generalized Gaussian ML (the primary estimator used for the data)
                def nllg(t, v=v):
                    """-ln L of the generalized Gaussian for error-free model velocities."""
                    b = np.exp(t[2])
                    if not 0.6 < b < 12:
                        return 1e30
                    return -np.sum(_gg_logpdf_conv(v, t[0], np.exp(t[1]), b, np.zeros_like(v)))
                vv = v if len(v) < 20000 else v[:20000]
                rg = optimize.minimize(lambda t: nllg(t, vv), [mu, np.log(np.sqrt(m2)), np.log(2.0)],
                                       method="Nelder-Mead", options=dict(maxiter=2000, xatol=1e-5, fatol=1e-5))
                o[f"kgg{comp}"] = gg_kurt(np.exp(rg.x[2]))
            o["ratio"] = o["sT"] / o["sR"]
            rows.append(o)
        # surface density for the outskirts comparison
        print(f"  {lab}: r_t/R_h = {m.r_t / Rh:.1f}", flush=True)
    df = pd.DataFrame(rows)
    g.save_csv(df, os.path.join(OUT, "model_ref.csv"))
    print(df.round(3).to_string(index=False))
    return df


if __name__ == "__main__":
    args = sys.argv[1:]
    cmd = args[0] if args else "all"
    names = g.survey_names(args[1:]) or g.SURVEY        # --survey2 / --survey3 / --ext allowed
    ext = "--ext-figs" in args
    names = [n for n in names if n != "--ext-figs"]
    if cmd in ("models", "all"):
        model_refs()
    if cmd == "shape":
        for n in names:
            p, G, K, xd, prof = load(n)
            sigf, vtf = sigma_ref(prof, p)
            sh = analyse_shape(n, p, K, xd, sigf, vtf)
            if len(sh):
                _, _, K13, _, _ = load(n, err_scale=1.3)
                sh = pd.concat([sh, analyse_shape(n, p, K13, xd, sigf, vtf, err_label="1.3", full=False)], ignore_index=True)
            g.save_csv(sh, os.path.join(OUT, f"{n}_shape.csv"))
    if cmd == "pops":
        for n in names:
            p, G, K, xd, prof = load(n)
            g.save_csv(analyse_pops(n, p, K, prof), os.path.join(OUT, f"{n}_pops.csv"))
    if cmd == "mass":
        for n in names:
            p, G, K, xd, prof = load(n)
            ms, info = analyse_mass(n, p, K, prof)
            g.save_csv(ms, os.path.join(OUT, f"{n}_mass.csv"))
            fr = os.path.join(OUT, f"{n}_result.json")
            r = json.load(open(fr))
            r["mass_info"] = info
            json.dump(r, open(fr, "w"), indent=1, default=float)
    if cmd in ("run", "all"):
        for n in names:
            run_cluster(n)
    if cmd in ("figs", "all"):
        import gaia_qualitative_figs as F
        F.main(ext=ext)
