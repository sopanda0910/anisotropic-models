"""Intrinsic velocity moments of a spherical DF f(E, L) by direct quadrature (G = 1).

At radius r, velocity-space polar coordinates (Binney 3.33): v_r = v cos(eta),
v_t = v sin(eta), L = r v sin(eta), d^3v = 2 pi v^2 dv sin(eta) d(eta).
f is even in v_r, so eta is integrated over [0, pi/2] and doubled.

Substitutions to tame integrable endpoint singularities (e.g. L^(-2 beta) at eta -> 0,
or f1 ~ (E_max - E)^(nu) at the escape speed):
   v   = v_max * (1 - (1-u)^2)          u   in [0,1]   (clusters nodes near v_max)
   eta: composite Gauss rule on log-spaced panels towards eta = 0 (gcdf/quad.py), which
        resolves the narrow radial cone of strongly anisotropic outskirts
"""
import numpy as np
from .quad import eta_rule, v_rule

_GL = {}


def _gl(n):
    """Cached Gauss-Legendre nodes and weights on [0, 1]."""
    if n not in _GL:
        x, w = np.polynomial.legendre.leggauss(n)
        _GL[n] = (0.5 * (x + 1), 0.5 * w)  # nodes/weights on [0, 1]
    return _GL[n]


def moments(df, pot, r, nv=96, neta=None):
    """Return dict with rho, rho_sr2 (rho sigma_r^2), rho_st2 (rho sigma_t^2), and
    sigma_r2, sigma_t2, beta, evaluated at radii r (array)."""
    r = np.atleast_1d(np.asarray(r, float))
    eps_b = getattr(df, "eps_break", None)
    eta, deta = eta_rule()     # log-panelled rule (gcdf/quad.py); `neta` kept for API compat
    out = {k: np.zeros_like(r) for k in ("rho", "rho_sr2", "rho_st2")}
    for i, ri in enumerate(r):
        phi = float(pot.phi(ri))
        vmax = np.sqrt(max(2 * (df.E_max - phi), 0.0))
        if vmax == 0:
            continue
        v, dv = v_rule(vmax, nv, df.E_max - phi, eps_b)  # (nv,) or (2 nv,) if split
        E = 0.5 * v * v + phi
        V, ETA = np.meshgrid(v, eta, indexing="ij")      # (nv, neta)
        L = ri * V * np.sin(ETA)
        Ef = np.broadcast_to(E[:, None], L.shape)
        f = df(Ef, L)
        w = dv[:, None] * deta[None, :]
        base = 4 * np.pi * V**2 * np.sin(ETA) * f * w   # 2 pi * 2 (eta symmetry)
        out["rho"][i] = base.sum()
        out["rho_sr2"][i] = (base * (V * np.cos(ETA)) ** 2).sum()
        out["rho_st2"][i] = (base * (V * np.sin(ETA)) ** 2).sum()
    rho = out["rho"]
    with np.errstate(invalid="ignore", divide="ignore"):
        out["sigma_r2"] = out["rho_sr2"] / rho
        out["sigma_t2"] = out["rho_st2"] / rho
        out["beta"] = 1 - out["sigma_t2"] / (2 * out["sigma_r2"])
    out["r"] = r
    return out
