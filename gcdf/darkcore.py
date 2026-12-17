"""Central dark mass of any size on top of a fitted escaper model, stellar density fixed (THEORY §21). G = 1, units of the model.

The dark mass (Plummer, mass M_d, scale a; a = 0: point mass) is added exactly to the potential. The reference DF of the bound stars is the
Eddington inversion of their density in the total potential; the escaper tail keeps its form in the new energies. A flat stellar core around a
compact mass needs f < 0: a point mass gets a Bahcall-Wolf cusp (its mass is included), and f is in all cases made non-decreasing in
binding energy (a weak cusp of captured stars), so f >= 0 always.
cusp_k (2026-12-15): the BW cusp has the fixed strength k = 1 (influence radius G M_bh / sigma^2), so the model is continuous as M_bh -> 0;
any remaining f < 0 is clipped exactly as for an extended mass. cusp_k=None restores the old search (k raised in steps of 2^(1/4) until
f >= 0), which jumped at M_bh = 0 and made ln L jagged in M_bh (PLAN.md 2026-12-15).
"""

import numpy as np

from .escapers import Escaper, _rho, lowered, tail
from .potential import SphericalPotential
from .mode1 import eddington_psi, _bw_cusp


class Base:
    """tabulated bound and total stellar density and potential of an Escaper model, on a grid reaching far inside its core"""

    def __init__(self, e):
        self.e = e
        # inside the model's first radius i0 the core is uniform: psi falls as r^2 and M grows as r^3
        r = np.geomspace(1e-6, 2e4, 7000)
        p0, i0 = -float(e.pot.phi(e.pot.r[0])), e.pot.r[0]
        rho0 = float(_rho(np.array(p0), e.f, e.E_cut))
        c = 2 * np.pi / 3 * rho0
        x = np.clip(r, i0, e.pot.r[-1])
        self.r, self.psi = r, np.where(r < i0, p0 + c * (i0**2 - r**2), -e.pot.phi(x))
        self.M = np.where(r < i0, 4 * np.pi / 3 * rho0 * r**3, e.pot.mass(x))
        # outside the last star: point-mass potential
        far = r > e.pot.r[-1]
        self.psi[far] = self.psi[~far][-1] + e.M_star * (1 / r[far] - 1 / r[~far][-1])
        self.rc, self.M_star = e.r_crit, e.M_star
        low = lambda eps: e.A * lowered(eps, e.g)
        # table ln rho(ln psi) of the bound component
        pp = np.concatenate([np.geomspace(1e-9, 1, 3000) * self.psi[0]])
        self._lp, self._lr = np.log(pp), np.log(np.maximum(_rho(pp, low, 0.0), 1e-300))
        u = np.geomspace(1e-6, self.rc * (1 - 1e-12), 4000)
        rb = self.bound(u)
        # central velocity dispersion squared from the Jeans equation
        self.sig2 = float(np.trapezoid(rb * np.interp(u, r, self.M) / u, np.log(u)) / rb[0])

    def bound(self, r):
        """density of the bound (lowered) component"""
        p = np.interp(np.log(np.maximum(r, 1e-12)), np.log(self.r), self.psi)
        return np.where(
            (r < self.rc) & (p > 0), np.exp(np.interp(np.log(np.maximum(p, 1e-300)), self._lp, self._lr)), 0.0
        )


class DarkCore:
    """Stellar density of `base` with dark masses added, and its isotropic distribution function.

    parts: list of (mu = M_dark / M_stars, a = Plummer scale in model units; a = 0 is a black hole with a cusp).
    Has the interface expected by gcdf.freeform.FreeForm.
    """

    class _E:
        E_max = 0.0

    df = _E()

    def __init__(self, base, parts=(), cusp_k=1.0, cusp_gamma=1.75):
        """cusp_k: the cusp joins the stellar density at cusp_k G M_bh / sigma0^2 (its size);
        cusp_gamma: its slope, rho ~ r^-gamma inside (7/4 = Bahcall-Wolf). Both free parameters since 2026-12-17.
        After construction, rho_cusp(r) is the density the cusp adds (zero without a black hole)."""
        b, e = base, base.e
        self.base = base
        r = b.r
        M, phi = b.M.copy(), -b.psi.copy()
        self.parts = parts = [(mu, a) for mu, a in parts if mu > 0]
        # add each dark mass exactly: Plummer mass and potential (a = 0: point mass)
        for mu, a in parts:
            m = mu * b.M_star
            s = np.sqrt(r * r + a * a)
            M += m * (r / s) ** 3
            phi -= m / s
        # Bahcall-Wolf cusp of captured stars around the black hole; its own mass and potential are included
        Mb = sum(mu for mu, a in parts if a == 0) * b.M_star
        rho = b.bound
        self.M_cusp = 0.0
        self.join_k = 0.0
        self.cusp_gamma = cusp_gamma
        self.rho_cusp = lambda x: np.zeros_like(np.asarray(x, float))
        ks = (0.0,) if Mb <= 0 else ((cusp_k,) if cusp_k else 2.0 ** (np.arange(13) / 4))
        for k in ks:
            M1, phi1 = M, phi
            if k:
                cx = _bw_cusp(b.bound, b.rc, k * Mb / b.sig2, 1.0, q=2.0, gamma=cusp_gamma)
                self.rho_cusp = cx
                rc = cx(r)
                lr = np.log(r)
                f = 4 * np.pi * r**3 * rc
                # mass of the cusp inside r, and the integral needed for its potential
                mc = np.r_[0.0, np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(lr))]
                g = mc / r
                h = np.r_[0.0, np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(lr))]
                M1, phi1 = M + mc, phi - mc[-1] / r[-1] - (h[-1] - h)
                self.M_cusp, self.join_k = float(mc[-1]), k
                rho = lambda x, cx=cx: b.bound(x) + cx(x)
            # zero of the potential at the critical radius; then Eddington inversion for the isotropic f
            phi1 = phi1 - np.interp(np.log(b.rc), np.log(r), phi1)
            self.pot = SphericalPotential(r, phi1, M1, phi_inf=0.0)
            fe = eddington_psi(rho, self.pot, 0.0, b.rc, psi_min=1e-5 * b.psi[0])
            ok = fe.values[fe.eps > 1e-3 * b.psi[0]]  # ignore the very edge of the bound stars
            self.g_neg = float(ok.min() / ok.max())
            if self.g_neg >= -1e-6:
                break
        self.rho, self.fe, self.psi0 = (
            rho,
            fe,
            float(b.psi[0]),
        )  # target density of the bound stars, its isotropic f (unclipped)
        self._le, self._lf = np.log(fe.eps), np.log(np.maximum.accumulate(np.maximum(fe.values, 1e-300)))
        self.r_t = self.r_crit = b.rc
        self.r_edge = e.r_edge
        self.E_cut = float(self.pot.phi(e.r_edge))
        self.q, self.eta, self.A, self.M_star = e.q, e.eta, e.A, b.M_star
        rr = np.geomspace(1e-3, 0.999999 * self.r_edge, 2000)
        self.M_unb = float(
            np.trapezoid(
                4
                * np.pi
                * rr**3
                * _rho(-self.pot.phi(rr), lambda x: e.A * e.q * tail(x, e.eta, self.E_cut), self.E_cut, True),
                np.log(rr),
            )
        )

    def f_bound(self, eps):
        """Isotropic f of the bound stars at eps, as a power law below the lowest tabulated energy."""
        le = np.log(np.maximum(eps, 1e-300))
        sl = (self._lf[40] - self._lf[0]) / (self._le[40] - self._le[0])
        return np.where(
            le < self._le[0],
            np.exp(self._lf[0] + sl * (le - self._le[0])),
            np.exp(np.interp(le, self._le, self._lf)),
        )
