"""Projected (on-sky) moments of a spherical, non-rotating model (THEORY T.4-T.7).

Given radial profiles rho(r), rho*sigma_r^2(r), beta(r) (callables or tabulated on a grid),
integrate along the line of sight z at projected radius R, r = sqrt(R^2 + z^2):

  Sigma          = 2 int_0^inf rho dz
  Sigma s_los^2  = 2 int_0^inf rho s_r^2 (1 - beta R^2/r^2) dz
  Sigma s_pmR^2  = 2 int_0^inf rho s_r^2 (1 - beta + beta R^2/r^2) dz
  Sigma s_pmT^2  = 2 int_0^inf rho s_r^2 (1 - beta) dz

(the z-form avoids the 1/sqrt(r^2 - R^2) singularity of the r-form.)
"""
import numpy as np
from scipy.interpolate import PchipInterpolator


def _loginterp(r, y):
    """Interpolate a positive profile in log-log; returns 0 beyond the grid."""
    lr = np.log(r)
    good = y > 0
    f = PchipInterpolator(lr[good], np.log(y[good]), extrapolate=False)
    def g(x):
        v = np.exp(f(np.log(x)))
        return np.nan_to_num(v, nan=0.0)
    return g


def project(r, rho, rho_sr2, beta, R, nz=400):
    """r, rho, rho_sr2, beta: arrays on a radial grid. R: projected radii.
    Returns dict Sigma, sig_los, sig_pmR, sig_pmT at R."""
    rho_i = _loginterp(r, rho)
    p_i = _loginterp(r, rho_sr2)
    b_i = PchipInterpolator(np.log(r), np.nan_to_num(beta), extrapolate=True)
    zmax = r[-1]
    R = np.atleast_1d(R)
    out = {k: np.zeros_like(R, dtype=float) for k in ("Sigma", "los", "pmR", "pmT")}
    for i, Ri in enumerate(R):
        # log-spaced z grid from tiny to zmax, plus z = 0
        z = np.concatenate([[0.0], np.geomspace(max(Ri, r[0]) * 1e-4, zmax, nz)])
        rr = np.sqrt(Ri * Ri + z * z)
        rr = np.clip(rr, r[0], r[-1])
        d = rho_i(rr)
        p = p_i(rr)
        b = np.clip(b_i(np.log(rr)), -50, 1)
        x = (Ri / rr) ** 2
        out["Sigma"][i] = 2 * np.trapezoid(d, z)
        out["los"][i] = 2 * np.trapezoid(p * (1 - b * x), z)
        out["pmR"][i] = 2 * np.trapezoid(p * (1 - b + b * x), z)
        out["pmT"][i] = 2 * np.trapezoid(p * (1 - b), z)
    S = out["Sigma"]
    return {"R": R, "Sigma": S,
            "sig_los": np.sqrt(out["los"] / S),
            "sig_pmR": np.sqrt(out["pmR"] / S),
            "sig_pmT": np.sqrt(out["pmT"] / S)}
