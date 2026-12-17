"""Flexible stellar density for the fixed-density models (THEORY §23).  G = 1, model units (r0 = 1).

Why. The black-hole limit failed on a fake cluster because the density was held at the single best fit to the star
counts, and a small error in the core density is enough to hide part of a black hole (r_updates/UPDATE.md §8.4). The
escaper family has only five shape parameters, so it cannot express every core that the counts allow. Here the
bound density gets a smooth multiplicative correction in the inner region,

    rho_b(r) -> rho_b(r) m(r),     ln m(r) = c_0 P(x) + sum_{k=1}^{K-1} c_k B(x - x_k),    x = ln r,

with B the uniform cubic B-spline (support 4h), knots x_k = x_lo + k h, and P(x) = sum_{j<=0} B(x - x_j) a smooth
step that is 1 inside x_lo - 2h and 0 outside x_lo + 2h. So:
  * c = 0 is the escaper model exactly;
  * inside r_lo the correction is a constant factor e^(c_0) (the core can be denser or less dense, but stays flat:
    a rise towards the centre is the job of the black-hole cusp, whose slope is a separate parameter);
  * beyond r_hi = r_lo e^((K+1) h) the density is untouched, so the tidal part of the model is unchanged;
  * ln m is twice continuously differentiable, so the Eddington and Volterra inversions see no kinks.
The coefficients c are nuisance parameters, fixed by the star counts (HST and Gaia) together with the velocities.

The potential and enclosed mass follow from the new density by Poisson's equation. The isotropic tail of unbound
stars is then re-evaluated in the new potential by DarkCore, as it already is when a dark mass is added; where the
correction acts (the core) the tail is a negligible part of the density.
"""

import numpy as np


def bspline3(t):
    """Uniform cubic B-spline of unit knot spacing, centred on 0 (support -2 < t < 2, peak 2/3)."""
    a = np.abs(t)
    return np.where(a < 1, 2 / 3 - a * a + 0.5 * a**3, np.where(a < 2, (2 - a) ** 3 / 6, 0.0))


class Modulation:
    """ln m(r) for coefficients c (length K) between r_lo and r_hi (model units).

    The K basis functions are the plateau P (index 0) and K - 1 bumps; their supports end exactly at r_hi.
    """

    def __init__(self, c, r_lo=0.1, r_hi=5.0):
        self.c = np.asarray(c, float)
        K = len(self.c)
        self.x_lo = np.log(r_lo)
        # the last bump is centred at x_lo + (K-1) h and ends 2h further out, at ln r_hi
        self.h = (np.log(r_hi) - self.x_lo) / (K + 1)
        self.r_lo, self.r_hi, self.K = r_lo, r_hi, K

    def basis(self, r):
        """Basis functions at radii r: array (K, len(r))."""
        t = (np.log(np.maximum(np.asarray(r, float), 1e-300)) - self.x_lo) / self.h
        # plateau: the sum of the bumps centred at j <= 0, which is 1 wherever all of them overlap (t <= -2)
        P = np.where(t <= -2, 1.0, sum(bspline3(t - j) for j in (0, -1, -2, -3)))
        return np.vstack([P] + [bspline3(t - k) for k in range(1, self.K)])

    def lnm(self, r):
        """ln m(r), for r of any shape."""
        r = np.asarray(r, float)
        return (self.c @ self.basis(r.ravel())).reshape(r.shape)

    def __call__(self, r):
        """m(r), the factor applied to the bound density."""
        return np.exp(self.lnm(r))


class ShapedBase:
    """A BoundBase (gcdf.clcore) whose bound density is multiplied by m(r); same interface, so DarkCore and CLForm
    accept it in place of the original.

    b0     BoundBase of the escaper model
    c      coefficients of the correction (all zero: b0 unchanged)
    r_lo, r_hi   extent of the correction (model units)
    """

    def __init__(self, b0, c, r_lo=0.1, r_hi=5.0):
        self.b0, self.e, self.rc, self.r = b0, b0.e, b0.rc, b0.r
        self.mod = Modulation(c, r_lo, r_hi)
        r, lr = b0.r, np.log(b0.r)
        # extra density and the mass it adds inside each radius (uniform inside the first grid point)
        d = b0.bound(r) * (self.mod(r) - 1)
        f = 4 * np.pi * r**3 * d
        dM = 4 * np.pi / 3 * r[0] ** 3 * d[0] + np.r_[0.0, np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(lr))]
        # Poisson: dpsi/dr = -M/r^2, so the extra psi is int_r^inf dM/r'^2 dr' (point mass beyond the grid)
        g = dM / r
        inner = np.r_[np.cumsum((0.5 * (g[1:] + g[:-1]) * np.diff(lr))[::-1])[::-1], 0.0]
        dpsi = inner + dM[-1] / r[-1]
        # keep psi = 0 at the critical radius, as in the escaper model
        dpsi -= np.interp(np.log(self.rc), lr, dpsi)
        self.M, self.psi = b0.M + dM, b0.psi + dpsi
        self.M_star = b0.M_star + float(dM[-1])
        self.dM = float(dM[-1])
        u = np.geomspace(1e-6, self.rc * (1 - 1e-12), 4000)
        rb = self.bound(u)
        # central velocity dispersion squared from the Jeans equation (sets the black hole's influence radius)
        self.sig2 = float(np.trapezoid(rb * np.interp(u, r, self.M) / u, np.log(u)) / rb[0])

    def bound(self, r):
        """Density of the bound stars: that of the escaper model times m(r)."""
        r = np.asarray(r, float)
        return self.b0.bound(r) * self.mod(r)


def projected_excess(rho_x, R, r_max, n=96):
    """Surface density of an extra 3D density rho_x(r) (zero beyond r_max) at projected radii R (model units).

    Sigma(R) = 2 int_R^r_max rho_x(r) r dr / sqrt(r^2 - R^2); with r = R cosh t this is
    2 R int_0^t_max rho_x(R cosh t) cosh t dt, which has no singular endpoint.
    """
    R = np.atleast_1d(np.asarray(R, float))
    x, w = np.polynomial.legendre.leggauss(n)
    out = np.zeros_like(R)
    ok = R < r_max
    tm = np.arccosh(r_max / R[ok])
    t = 0.5 * (x + 1)[None] * tm[:, None]
    rr = R[ok, None] * np.cosh(t)
    out[ok] = 2 * R[ok] * (rho_x(rr) * np.cosh(t) * 0.5 * w[None] * tm[:, None]).sum(1)
    return out


def surface_excess(base, R, model=None, n=96):
    """Change in surface density at R (model units) caused by the correction m(r) and, if `model` (a DarkCore built
    on `base`) holds a black hole, by its cusp. Add it to the escaper model's own surface density for the counts."""
    out = np.zeros_like(np.atleast_1d(np.asarray(R, float)))
    if base is None and model is not None:
        base = model.base
    if isinstance(base, ShapedBase) and np.any(base.mod.c != 0):
        out += projected_excess(lambda r: base.b0.bound(r) * (base.mod(r) - 1), R, base.mod.r_hi, n)
    if model is not None and model.M_cusp > 0:
        # the cusp's excess falls as r^(-2 gamma) outside its join radius; far beyond it is negligible
        r_join = model.join_k * sum(mu for mu, a in model.parts if a == 0) * base.M_star / base.sig2
        out += projected_excess(model.rho_cusp, R, min(200 * r_join, base.rc), 4 * n)
    return out
