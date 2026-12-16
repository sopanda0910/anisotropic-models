"""Shared quadrature rules.

eta_rule: nodes/weights for integrals over the velocity polar angle eta in [0, pi/2].
Composite Gauss-Legendre on panels whose edges are spaced logarithmically towards eta = 0:
  [0, e^-n_dec], [e^-n_dec, e^-(n_dec-1)], ..., [0.1, 1] (in units of pi/2, decades).
Anisotropy factors such as Michie's exp(-L^2/2ra^2) or Cuddeford-Louis at k >> 1 confine
the integrand to sin(eta) < ~ L_a/(r v), a cone that becomes very narrow far from the centre
(strongly radial haloes). A single Gauss rule, even with an s^2 map, under-resolves it.
This rule resolves features down to eta ~ 1e-n_dec at fixed cost.

v_rule: nodes/weights for integrals over speed v in [0, v_max], mapped by
v = v_max (1 - (1-u)^2) to cluster nodes near the escape speed (where f1 ~ eps^nu).
If the DF has a kink at binding energy eps_b (black-hole cusp, gcdf.df.f1_bh_cusp), it sits
at v_b = sqrt(2 (psi - eps_b)); the rule is then split there into [0, v_b] (plain Gauss)
and [v_b, v_max] (mapped), so neither panel straddles the kink.
"""
import numpy as np
from functools import lru_cache


@lru_cache(maxsize=16)
def eta_rule(n_panel=8, n_dec=7):
    """Nodes and weights on [0, pi/2], Gauss-Legendre in panels that shrink by decades towards eta = 0."""
    x, w = np.polynomial.legendre.leggauss(n_panel)
    x, w = 0.5 * (x + 1), 0.5 * w
    edges = 0.5 * np.pi * np.concatenate([[0.0], 10.0 ** np.arange(-n_dec, 1)])
    a, b = edges[:-1], edges[1:]
    eta = (a[:, None] + (b - a)[:, None] * x[None, :]).ravel()
    weight = ((b - a)[:, None] * w[None, :]).ravel()
    return eta, weight


_GLV = {}


def _gl01(n):
    """Cached Gauss-Legendre nodes and weights on [0, 1]."""
    if n not in _GLV:
        x, w = np.polynomial.legendre.leggauss(n)
        _GLV[n] = (0.5 * (x + 1), 0.5 * w)
    return _GLV[n]


def v_rule(vmax, n, psi=None, eps_break=None):
    """Speed nodes v and weights dv on [0, vmax] (see module docstring).
    psi = E_max - Phi(r) (relative potential); eps_break = kink of f in eps, or None."""
    u, wu = _gl01(n)
    if eps_break is None or psi is None or psi <= eps_break:
        return vmax * (1 - (1 - u) ** 2), vmax * 2 * (1 - u) * wu
    vb = np.sqrt(2 * (psi - eps_break))
    v_in, w_in = vb * u, vb * wu
    span = vmax - vb
    v_out = vb + span * (1 - (1 - u) ** 2)
    w_out = span * 2 * (1 - u) * wu
    return np.concatenate([v_in, v_out]), np.concatenate([w_in, w_out])
