"""Isotropic models with a smooth bound-unbound transition (THEORY §20). G = 1, sigma = 1, r0 = 1, Phi(r_crit) = 0, eps = -E:

    f = lowered(g; eps) [eps > 0]  +  q t(eps),    t = 1 + eps/eta^2 (eps > 0),  exp(eps/eta^2) (-E_cut < eps < 0)

f and df/deps are continuous at eps = 0 (g > 1). g = 2, q = 1 - B is the SPES model of Claydon et al. (2019). q = 0: the King family.
The unbound stars are cut at E_cut = Phi(D r_crit). The density depends on psi only, so Poisson is an ODE with a 1D table (~0.05 s).
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import gammainc

from .potential import SphericalPotential

# Gauss-Legendre nodes and weights on [0, 1]
_x, _w = np.polynomial.legendre.leggauss(48)
_x, _w = 0.5 * (_x + 1), 0.5 * _w


def lowered(eps, g):
    """Lowered isothermal energy function e^eps P(g, eps), zero for eps <= 0 (P: regularised incomplete gamma function)."""
    e = np.maximum(eps, 0.0)
    return np.exp(e) * gammainc(g, e)


def tail(eps, eta, E_cut):
    """Energy function t(eps) of the stars close to and above the escape energy, cut at eps = -E_cut."""
    i = 1.0 / eta**2
    return np.where(eps > 0, 1 + eps * i, np.exp(np.minimum(eps, 0) * i)) * (eps > -E_cut)


def _rho(psi, f, E_cut, unbound_only=False):
    """Density at potential psi: 4 pi int f(psi - v^2/2) v^2 dv. The integral is split at eps = 0, where f has a kink."""
    psi = np.asarray(psi, float)
    # vb: escape speed (eps = 0); vm: speed at which the unbound stars are cut off (eps = -E_cut)
    vb, vm = np.sqrt(2 * np.maximum(psi, 0)), np.sqrt(2 * np.maximum(psi + E_cut, 0))
    out = np.zeros(psi.shape)
    for a, b in ((vb, vm),) if unbound_only else ((0 * vb, vb), (vb, vm)):
        v = a[..., None] + (b - a)[..., None] * _x
        out += 4 * np.pi * (b - a) * np.sum(_w * v * v * f(psi[..., None] - 0.5 * v * v), -1)
    return out


class Escaper:
    """Isotropic cluster model with bound and unbound stars.

    W0    central potential;  g: how gradually the bound stars are truncated (1 King, 2 Wilson)
    q     amplitude of the unbound stars (0: none);  eta: their energy scale
    D     the unbound stars extend to the potential at D r_crit;  n_fix: limit on the iterations for E_cut
    Attributes used elsewhere: pot (potential), r_crit = r_t (critical radius), r_edge (= D r_crit), E_cut,
    M_star (total mass), f_pe (mass fraction of unbound stars).
    """

    def __init__(self, W0, g, q=0.0, eta=0.4, D=3.0, n_fix=40):
        self.W0, self.g, self.q, self.eta, self.D = W0, g, q, eta, D
        Ec = 0.0 if q == 0 else 0.3 * W0
        # E_cut = Phi(D r_crit) depends on the solution itself: iterate to a fixed point
        for it in range(n_fix):
            r, psi, M, rc = self._solve(Ec)
            if q == 0:
                break
            new = (
                -float(np.interp(D * rc, r, psi))
                if D * rc < r[-1]
                else -float(psi[-1] - M[-1] * (1 / r[-1] - 1 / (D * rc)))
            )
            done = abs(new / Ec - 1) < 1e-6
            Ec = new
            if done:
                break
        self.converged = q == 0 or done
        self.r_t = self.r_crit = rc
        self.E_cut = Ec
        self.r_edge = D * rc if q > 0 else rc
        # continue the potential outside the last star as that of a point mass
        ext = np.geomspace(r[-1] * 1.02, r[-1] * 1e3, 200)
        self.pot = SphericalPotential(
            np.r_[r, ext],
            -np.r_[psi, psi[-1] + M[-1] * (1 / ext - 1 / r[-1])],
            np.r_[M, 0 * ext + M[-1]],
            phi_inf=-(psi[-1] - M[-1] / r[-1]),
        )
        self.M_star = M[-1]
        rr = np.geomspace(1e-3, 0.999999 * self.r_edge, 3000)
        self.M_unb = (
            0.0
            if q == 0
            else float(
                np.trapezoid(4 * np.pi * rr**3 * _rho(-self.pot.phi(rr), self.f, Ec, True), np.log(rr))
            )
        )
        self.f_pe = self.M_unb / self.M_star

    def f(self, eps):
        """Distribution function of all stars, at eps = Phi(r_crit) - E."""
        return self.A * (
            lowered(eps, self.g) + (self.q * tail(eps, self.eta, self.Ec) if self.q > 0 else 0.0)
        )

    def f_bound(self, eps):
        """Distribution function of the lowered (bound) component alone."""
        return self.A * lowered(eps, self.g)

    class _E:
        E_max = 0.0

    df = _E()

    def _solve(self, Ec):
        """Solve Poisson's equation for a trial E_cut = Ec. Returns r, psi, M and the critical radius (psi = 0)."""
        self.A, self.Ec = 1.0, Ec
        # central density 9/(4 pi), which makes r0 the King radius
        self.A = 9 / (4 * np.pi) / float(_rho(np.array(self.W0), self.f, Ec))
        p = np.sort(
            np.r_[np.linspace(-Ec, self.W0, 1500), self.W0 * np.linspace(0, 0.1, 300) ** 2]
        )  # dense near the edge of the bound stars
        rho = _rho(p, self.f, Ec)

        def rhs(x, y):
            r = np.exp(x)
            d = np.interp(y[0], p, rho) if y[0] > -Ec else 0.0
            return [-y[1] / r, 4 * np.pi * r**3 * d]

        x0 = np.log(1e-3)
        y0 = [self.W0 - 1.5 * 1e-6, 3 * 1e-9]
        # events: psi = 0 (critical radius), and psi = -E_cut (last unbound star; stop there)
        cross = lambda x, y: y[0]
        stop = lambda x, y: y[0] + Ec + 1e-9
        stop.terminal = True
        s = solve_ivp(rhs, (x0, np.log(3e3)), y0, rtol=1e-8, atol=1e-11, events=(cross, stop), max_step=0.02)
        if not len(s.t_events[0]):
            raise ValueError("no edge")
        return np.exp(s.t), s.y[0], s.y[1], float(np.exp(s.t_events[0][0]))
