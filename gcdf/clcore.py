"""Cuddeford-Louis anisotropy at FIXED stellar density, on an escaper model with any dark mass.
(The test asked for in docs/BRIEF.md; THEORY section 17, eq. T.39.)

    f(E, L) = g(eps) [1 + L^2 / (2 ra^2 (eps + E_cut))]^(-alpha)   for eps = Phi(r_crit) - E > 0,
              plus the isotropic tail of unbound stars (eps < 0).

* alpha > 0: radial outside ra; alpha < 0: tangential. In a Plummer sphere beta -> alpha at large r.
* The energy in the bracket is counted from the top of the unbound stars (eps = -E_cut), not from the escape energy,
  where the bracket would be singular.
* "Bound stars" are ALL stars with eps > 0 (see BoundBase), including the part of the escaper law above the edge; the
  tail holds only the stars with eps < 0.
* The density of the bound stars is that of `base`, whatever ra, alpha and the dark mass. g(eps) follows from it by
  inversion in the full potential, so the same stars make the density and the gravity.
* g < 0 (reported as g_neg) means that no such model exists.

Units: G = sigma = r0 = 1 (model units).
"""

import numpy as np
from numba import njit, prange

from .darkcore import Base, DarkCore
from .freeform import FreeForm
from .inversion import volterra
from .df import h_cuddeford_louis
from .escapers import _rho, lowered, tail


class BoundBase(Base):
    """Base whose bound density holds every star with eps > 0"""

    def __init__(self, e):
        super().__init__(e)
        pp = np.exp(self._lp)
        # table ln rho(ln psi) of the bound stars: lowered model plus the bound part of the escaper law
        self._lr = np.log(
            np.maximum(
                _rho(
                    pp,
                    lambda x: e.A * (lowered(x, e.g) + e.q * tail(np.maximum(x, 0), e.eta, 0.0 + 1e-300)),
                    0.0,
                ),
                1e-300,
            )
        )
        u = np.geomspace(1e-6, self.rc * (1 - 1e-12), 4000)
        rb = self.bound(u)
        # central velocity dispersion squared from the Jeans equation, sigma^2 = int rho M / r^2 dr / rho(0)
        self.sig2 = float(np.trapezoid(rb * np.interp(u, self.r, self.M) / u, np.log(u)) / rb[0])


@njit(parallel=True, cache=True)
def _cl_tables(R, V, z, wz, psi, n, y0, dy, lf, ira2, alpha, Ecut, qA, ieta2):
    """Project f(E, L) along the line of sight: velocity distributions at each projected radius R[q].

    z, wz     line-of-sight positions and weights;  psi = Phi(r_crit) - Phi at each (R, z)
    V, n      velocity range +-V[q], divided into n cells per axis (only the positive half is stored)
    y0, dy, lf   table of ln g on a uniform grid in ln eps
    ira2, alpha, Ecut   1/ra^2, alpha and E_cut of the Cuddeford-Louis factor
    qA, ieta2    amplitude q A and 1/eta^2 of the unbound tail
    Returns pm[q, v_R, v_T] (proper motions) and los[q, v_z] (line of sight), as surface density per velocity cell.
    """
    h, nR = n // 2, len(R)
    pm, los = np.zeros((nR, h, h)), np.zeros((nR, h))
    for q in prange(nR):
        dv = 2 * V[q] / n
        for m in range(z.shape[1]):
            r2, zz, w = R[q] ** 2 + z[q, m] ** 2, z[q, m], wz[q, m] * dv**3
            for a in range(h):
                vR = (a + 0.5) * dv
                for b in range(h):
                    vT = (b + 0.5) * dv
                    for c in range(h):
                        vz = (c + 0.5) * dv
                        eps = psi[q, m] - 0.5 * (vR * vR + vT * vT + vz * vz)
                        # beyond the cut-off of the unbound stars: no star, and none at larger v_z
                        if eps <= -Ecut:
                            break
                        g = 0.0
                        # unbound stars (isotropic); the factor 2 counts both signs of z
                        if qA > 0 and eps <= 0:
                            g = 2 * qA * (1 + eps * ieta2 if eps > 0 else np.exp(eps * ieta2)) * w
                        if eps > 0:
                            # bound stars: interpolate ln g, then apply the Cuddeford-Louis factor
                            t = (np.log(eps) - y0) / dy
                            i = min(max(int(t), 0), len(lf) - 2)
                            f = np.exp(lf[i] + min(max(t - i, 0.0), 1.0) * (lf[i + 1] - lf[i])) * w
                            if alpha == 0.0:
                                g += 2 * f
                            else:
                                # L^2 differs between +z and -z when v_R and v_z are given, so sum the two
                                for s in (1.0, -1.0):
                                    L2 = r2 * vT * vT + (s * zz * vR - R[q] * vz) ** 2
                                    g += f * (1 + 0.5 * L2 * ira2 / (eps + Ecut)) ** (-alpha)
                        pm[q, a, b] += 2 * g  # both signs of v_z (and, inside g, of z)
                        los[q, c] += 4 * g
    return pm, los


class CLForm(FreeForm):
    """Cuddeford-Louis model at the density of `base`, with the interface of FreeForm (used by gcdf.freeform.Fit).

    base       BoundBase: the fixed stellar density
    parts      dark masses, list of (M_dark / M_stars, Plummer scale in model units; 0 = black hole with cusp)
    ra, alpha  anisotropy radius (model units) and Cuddeford-Louis exponent; ra = inf or alpha = 0 is isotropic
    n, nR, nz  velocity cells per axis, projected radii, line-of-sight points
    N          number of energies in the inversion for g
    Attributes: g_neg = min g / max g (negative: no such model), residual = error of the inversion.
    """

    def __init__(self, base, parts=(), ra=np.inf, alpha=0.0, n=40, nR=70, nz=48, R_min=2e-3, N=240):
        m = self.model = DarkCore(base, parts)
        self.ra, self.alpha = ra, alpha
        iso = not np.isfinite(ra) or alpha == 0
        # 1. energy part g(eps): known for the isotropic case, otherwise by Volterra inversion of the density
        fe, target, emax = m.fe, m.rho, -float(m.pot.phi(m.pot.r[0]))
        if iso:
            le, f = np.log(fe.eps), fe.values
            self.residual = 0.0
        else:
            rho = lambda r: np.maximum(target(np.minimum(r, base.rc * (1 - 1e-9))), 1e-300)
            g = volterra(
                rho,
                m.pot,
                h_cuddeford_louis(ra, alpha, E_max=m.E_cut),
                E_max=0.0,
                N=N,
                f_ref=fe,
                end_frac=min(1e-6, 1e-5 * m.psi0 / emax),
            )
            le = np.linspace(np.log(g.eps[0]), np.log(g.eps[-1]), 6000)
            f = g(-np.exp(le))
            self.residual = float(np.max(np.abs(g.residual)))
        ok = np.exp(le) > 1e-3 * m.psi0
        self.g_neg = float(f[ok].min() / f[ok].max())
        # 2. attributes expected by gcdf.freeform (one component)
        self.E_max, self.K, self.Kt, self.xn, self.kn = 0.0, 1, 1, np.arange(1.0), np.arange(1.0)
        # 3. ln g on a uniform grid in ln eps, continued as a power law below the lowest energy
        k = max(np.searchsorted(le, le[0] + np.log(10.0)), 2)
        sl = np.log(max(f[k], 1e-300) / max(f[0], 1e-300)) / (le[k] - le[0])
        y = np.linspace(le[0] - 8, le[-1], 6000)
        lf = np.interp(y, le, np.log(np.maximum(f, 1e-300)))
        lo = y < le[0]
        lf[lo] = lf[~lo][0] + sl * (y[lo] - le[0])
        # 4. projection: substitution z = R sinh t, which resolves both the core and the halo
        rout = float(m.r_edge)
        R = np.geomspace(R_min, 0.98 * rout, nR)
        self.R, self.n = R, n
        self.V = np.sqrt(2 * (m.E_cut - m.pot.phi(R)))
        x, w = np.polynomial.legendre.leggauss(nz)
        tm = np.arcsinh(np.sqrt(rout**2 - R**2) / R)
        t = 0.5 * (x + 1)[None] * tm[:, None]
        z, wz = R[:, None] * np.sinh(t), 0.5 * w[None] * tm[:, None] * R[:, None] * np.cosh(t)
        psi = -m.pot.phi(np.sqrt(R[:, None] ** 2 + z**2))
        pm, los = _cl_tables(
            R,
            self.V,
            z,
            wz,
            psi,
            n,
            y[0],
            y[1] - y[0],
            lf,
            0.0 if iso else 1 / ra**2,
            0.0 if iso else float(alpha),
            m.E_cut,
            m.q * m.A,
            1 / m.eta**2,
        )
        # 5. surface density (4 quadrants), and tables normalised by it
        self.S0 = 4 * pm.sum((1, 2))
        self.S = self.S0[:, None]
        self.pm, self.los = (pm / self.S0[:, None, None])[..., None], (los / self.S0[:, None])[..., None]
        xx = np.geomspace(R[0], R[-1], 2000)
        s = np.exp(np.interp(np.log(xx), np.log(R), np.log(self.S0)))
        # total projected number, with a uniform disc inside the first radius
        self.M2d = np.trapezoid(2 * np.pi * xx * xx * s, np.log(xx)) + np.pi * R[0] ** 2 * self.S0[0]
