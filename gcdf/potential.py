"""Spherical potentials (G = 1).

A `SphericalPotential` stores Phi(r) and M(r) on a log-spaced radial grid and provides
the derived functions the DF machinery needs:

  phi(r), mass(r), dphidr(r), r_of_phi(Phi)        (Phi must increase monotonically with r)
  rc_of_E(E), Lc_of_E(E)                          circular-orbit radius / angular momentum
  peri_apo(E, L), Tr(E, L)                        pericentre, apocentre, radial period

Constructors:
  SphericalPotential.from_functions(phi, mass)     analytic potentials (tests)
  SphericalPotential.from_density(rho, extra_mass) Poisson solve for a density rho(r),
                                                    plus optional extra enclosed mass
                                                    (dark matter halo, black hole), THEORY §11.
"""
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq


class SphericalPotential:
    """Spherical potential tabulated on radii r: Phi(r), M(r), and the circular orbit of each energy (G = 1)."""
    def __init__(self, r, phi, mass, phi_inf=0.0):
        r = np.asarray(r, float)
        self.r = r
        self.phi_grid = np.asarray(phi, float)
        self.mass_grid = np.asarray(mass, float)
        self.phi_inf = phi_inf
        lr = np.log(r)
        self._phi = CubicSpline(lr, self.phi_grid)
        self._lm = PchipInterpolator(lr, np.log(np.maximum(self.mass_grid, 1e-300)))
        # inverse r(Phi): Phi increases with r
        if np.any(np.diff(self.phi_grid) <= 0):
            raise ValueError("Phi(r) must increase strictly with r")
        self._lr_of_phi = PchipInterpolator(self.phi_grid, lr)
        # circular orbits: E_c(r) = Phi + M/(2r), increasing with r
        Ec = self.phi_grid + self.mass_grid / (2 * r)
        self._Ec_grid = Ec
        self._lrc_of_E = PchipInterpolator(Ec, lr)
        self.phi0 = self.phi_grid[0]          # ~ central potential
        self.phi_max = self.phi_grid[-1]      # potential at the outer grid edge

    # --------------------------------------------------------------- constructors
    @classmethod
    def from_functions(cls, phi, mass, rmin=1e-5, rmax=1e5, n=4000):
        r = np.geomspace(rmin, rmax, n)
        return cls(r, phi(r), mass(r))

    @classmethod
    def from_density(cls, rho, extra_mass=None, rmin=1e-5, rmax=1e5, n=4000):
        """Solve Poisson for density rho(r) (vectorised callable), plus optional extra
        enclosed mass extra_mass(r). Phi(inf) = 0."""
        r = np.geomspace(rmin, rmax, n)
        dens = rho(r)
        # M(r) = int 4 pi r^2 rho dr; add the analytic inner piece assuming rho ~ const
        m = cumulative_trapezoid(4 * np.pi * r**3 * dens, np.log(r), initial=0.0)
        m += 4 * np.pi / 3 * r[0] ** 3 * dens[0]
        if extra_mass is not None:
            m = m + extra_mass(r)
        # Phi(r) = -M(rmax)/rmax - int_r^rmax M(r')/r'^2 dr'   (all mass treated as enclosed
        # beyond rmax, i.e. Keplerian outside the grid; rmax must be far outside the system)
        g_dlnr = m / r                       # (M/r^2) * r  for integration in ln r
        inner_to_r = cumulative_trapezoid(g_dlnr, np.log(r), initial=0.0)
        phi = -m[-1] / r[-1] - (inner_to_r[-1] - inner_to_r)
        return cls(r, phi, m)

    # --------------------------------------------------------------- basic functions
    def phi(self, r):
        return self._phi(np.log(r))

    def dphidr(self, r):
        return self.mass(r) / np.asarray(r) ** 2

    def mass(self, r):
        return np.exp(self._lm(np.log(r)))

    def r_of_phi(self, phi):
        return np.exp(self._lr_of_phi(phi))

    def vesc(self, r):
        return np.sqrt(2 * (self.phi_inf - self.phi(r)))

    # --------------------------------------------------------------- orbits
    def rc_of_E(self, E):
        return np.exp(self._lrc_of_E(E))

    def Lc_of_E(self, E):
        rc = self.rc_of_E(E)
        return np.sqrt(self.mass(rc) * rc)

    def peri_apo(self, E, L):
        """Roots of 2(E - Phi) - L^2/r^2 = 0 bracketing the circular radius."""
        rc = float(self.rc_of_E(E))
        f = lambda r: 2 * (E - self.phi(r)) - L * L / (r * r)
        if L <= 0:
            rp = 0.0
        else:
            lo = self.r[0]
            rp = brentq(f, lo, rc) if f(lo) < 0 else lo
        hi = self.r[-1]
        ra = brentq(lambda r: 2 * (E - self.phi(r)) - L * L / (r * r), rc, hi) if f(hi) < 0 else hi
        return rp, ra

    def Tr(self, E, L, n=64):
        """Radial period T_r = 2 int_{rp}^{ra} dr / v_r, with r = m + d sin(theta)
        to remove the inverse-square-root endpoint singularities."""
        rp, ra = self.peri_apo(E, L)
        if ra <= rp:
            return np.nan
        x, w = np.polynomial.legendre.leggauss(n)
        th = 0.5 * np.pi * x
        mid, half = 0.5 * (ra + rp), 0.5 * (ra - rp)
        r = mid + half * np.sin(th)
        vr2 = 2 * (E - self.phi(r)) - L * L / (r * r)
        # dr = half cos(th) dth ; v_r ~ sqrt(...) ~ cos(th) near the ends -> ratio finite
        integrand = half * np.cos(th) / np.sqrt(np.maximum(vr2, 1e-300))
        return 2 * np.sum(w * integrand) * 0.5 * np.pi


    # --------------------------------------------------------------- vectorised orbits
    def peri_apo_vec(self, E, L, n_iter=60):
        """Vectorised pericentre/apocentre by bisection in ln r (arrays E, L)."""
        E, L = np.broadcast_arrays(np.asarray(E, float), np.asarray(L, float))
        lrc = np.log(self.rc_of_E(E))
        f = lambda lr: 2 * (E - self.phi(np.exp(lr))) - L * L * np.exp(-2 * lr)
        lo, hi = np.full(E.shape, np.log(self.r[0])), lrc.copy()      # f(lo) < 0 <= f(hi)
        for _ in range(n_iter):
            mid = 0.5 * (lo + hi); fm = f(mid)
            lo = np.where(fm < 0, mid, lo); hi = np.where(fm < 0, hi, mid)
        rp = np.where(L > 0, np.exp(0.5 * (lo + hi)), 0.0)
        lo, hi = lrc.copy(), np.full(E.shape, np.log(self.r[-1]))     # f(lo) >= 0 > f(hi)
        for _ in range(n_iter):
            mid = 0.5 * (lo + hi); fm = f(mid)
            lo = np.where(fm >= 0, mid, lo); hi = np.where(fm >= 0, hi, mid)
        ra = np.exp(0.5 * (lo + hi))
        return rp, ra

    def Tr_vec(self, E, L, n=48):
        """Vectorised radial period (same substitution as Tr)."""
        rp, ra = self.peri_apo_vec(E, L)
        x, w = np.polynomial.legendre.leggauss(n)
        th = 0.5 * np.pi * x
        mid, half = 0.5 * (ra + rp), 0.5 * (ra - rp)
        r = mid[..., None] + half[..., None] * np.sin(th)
        Eb, Lb = np.broadcast_arrays(np.asarray(E, float), np.asarray(L, float))
        vr2 = 2 * (Eb[..., None] - self.phi(r)) - (Lb[..., None] / r) ** 2
        integ = half[..., None] * np.cos(th) / np.sqrt(np.maximum(vr2, 1e-300))
        return 2 * np.sum(w * integ, -1) * 0.5 * np.pi


# ---------------------------------------------------------------- analytic models
def hernquist(M=1.0, a=1.0):
    """(rho, Phi, M) of a Hernquist sphere of mass M and scale a, as functions of r."""
    rho = lambda r: M * a / (2 * np.pi * r * (r + a) ** 3)
    phi = lambda r: -M / (r + a)
    mass = lambda r: M * r**2 / (r + a) ** 2
    return rho, phi, mass


def plummer(M=1.0, b=1.0):
    """(rho, Phi, M) of a Plummer sphere of mass M and scale b, as functions of r."""
    rho = lambda r: 3 * M / (4 * np.pi * b**3) * (1 + (r / b) ** 2) ** -2.5
    phi = lambda r: -M / np.sqrt(r * r + b * b)
    mass = lambda r: M * r**3 / (r * r + b * b) ** 1.5
    return rho, phi, mass
