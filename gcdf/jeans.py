"""Fast spherical Jeans model of a globular cluster with a free density, anisotropy, black hole and dark mass.

Why. The distribution-function models (gcdf/clcore.py) are exact and guarantee f >= 0, but one model costs ~0.5 s, so a
profile over the black-hole mass with ~14 free parameters took hours. Following Vitral et al. (2022, MNRAS 514, 806;
NGC 3201 and NGC 6397), the mass question is asked here with the Jeans equation: it needs only the density and the
anisotropy profile, and one model costs about a millisecond. The distribution-function models remain the check that
an f >= 0 exists for the answers (THEORY §23-24).

Everything is done in angular radius x [arcmin], so the shape of the model does not depend on the distance D; D enters
only through c = pc per arcmin = 0.29089 D[kpc] and the conversion of proper motions (k = 4.7405 D km/s per mas/yr).

Model (THEORY §24):
  tracer density   nu(x) = nu_ref(x) exp(sum_k c_k B_k(ln x)): the counts-only escaper density times a smooth free
                   correction (gcdf.flexcore.Modulation: plateau inside x_lo, cubic B-splines, untouched beyond x_hi)
  mass             mass follows the tracer (one stellar population, no mass segregation), total stellar mass M*,
                   plus a central black hole mu M* and an extended dark component (Plummer, mass mu_d M*, scale a_d)
  anisotropy       beta(x) = (beta_0 + beta_inf (x/x_a)^n) / (1 + (x/x_a)^n)   (Baes & van Hese 2007)
  Jeans            nu sigma_r^2 (x) = (G M*/c) / f(x) int_x^inf f(s) nu(s) m(s) / s^2 ds,   f = exp(int 2 beta / x dx),
                   m(s) = enclosed mass / M*
  projection       Sigma sigma_los^2 = 2 int_R^inf (1 - beta R^2/r^2) nu sigma_r^2 r dr / sqrt(r^2 - R^2)
                   Sigma sigma_R^2   = 2 int (1 - beta + beta R^2/r^2) ...,   Sigma sigma_T^2 = 2 int (1 - beta) ...
                   (Binney & Mamon 1982); the line-of-sight integral is done with r = R cosh t and Gauss-Legendre
                   nodes in t, as a fixed matrix acting on the radial grid, so every projection is one matrix product.

The line-of-sight velocity distribution at each R is taken to be Gaussian with these moments; that is the main
approximation of the Jeans approach. The fake clusters, drawn from distribution functions whose velocity distributions
are not Gaussian, measure what it costs.
"""

import numpy as np
from numba import njit
from gcdf.flexcore import Modulation


@njit(cache=True)
def _jeans_inward(lnf, g, dl):
    """p(x_i) = int_{x_i}^{edge} f(s)/f(x_i) g(s) dln s by the trapezoid rule, integrated inwards so that only ratios
    f(x_{i+1})/f(x_i) appear (no overflow or underflow however steep f is). g = nu m / x (the integrand times s)."""
    n = len(g)
    p = np.zeros(n)
    for i in range(n - 2, -1, -1):
        e = np.exp(lnf[i + 1] - lnf[i])
        p[i] = e * p[i + 1] + 0.5 * dl[i] * (g[i] + e * g[i + 1])
    return p

G_PC = 4.30091e-3  # gravitational constant [pc (km/s)^2 / Msun]
PC_PER_ARCMIN_KPC = 1000 * np.pi / (180 * 60)  # pc per arcmin at 1 kpc
K_PM = 4.7405  # km/s per (mas/yr kpc)


class JeansGrid:
    """Fixed grids and matrices for one cluster: radial grid x, projected grid R, projection matrices, density basis.

    ref_x, ref_nu   reference tracer density (any normalisation) on a grid of x [arcmin]
    x_lo, x_hi, K   range and number of the density correction functions (see gcdf.flexcore.Modulation)
    """

    def __init__(self, ref_x, ref_nu, x_lo=0.02, x_hi=40.0, K=8, nr=1200, nR=160, nt=96, R_min=2e-3):
        self.x_edge = float(ref_x[-1])
        self.x = np.geomspace(1e-4, self.x_edge, nr)
        self.lx = np.log(self.x)
        lnu = np.log(np.maximum(ref_nu, 1e-300))
        # inside the reference grid's first point the core is flat
        self.lnu_ref = np.interp(self.lx, np.log(ref_x), lnu)
        self.lnu_ref[self.x >= self.x_edge] = np.log(1e-300)
        self.mod = Modulation(np.zeros(K), r_lo=x_lo, r_hi=x_hi)
        self.B = self.mod.basis(self.x)  # (K, nr)
        self.K = K
        # trapezoid weights in ln x for cumulative integrals
        self.dl = np.diff(self.lx)
        # projected radii and projection matrices
        self.R = np.geomspace(R_min, self.x_edge * 0.995, nR)
        self.lR = np.log(self.R)
        t, w = np.polynomial.legendre.leggauss(nt)
        P0 = np.zeros((nR, nr))
        P2 = np.zeros((nR, nr))
        for j, R in enumerate(self.R):
            tm = np.arccosh(self.x_edge / R)
            tt = 0.5 * (t + 1) * tm
            r = R * np.cosh(tt)
            wt = 2 * w * 0.5 * tm * R * np.cosh(tt)  # 2 int g(r) r dr / sqrt(r^2-R^2) = 2 int g(R cosh t) R cosh t dt
            # linear interpolation in ln r onto the radial grid
            i = np.clip(np.searchsorted(self.lx, np.log(r)) - 1, 0, nr - 2)
            a = np.clip((np.log(r) - self.lx[i]) / self.dl[i], 0, 1)
            for q, v in ((i, wt * (1 - a)), (i + 1, wt * a)):
                np.add.at(P0[j], q, v)
                np.add.at(P2[j], q, v * (R / r) ** 2)
        self.P0, self.P2 = P0, P2
        # central sigma_r^2 (per G M*/c) of the reference model, isotropic, no dark mass: sets the cusp's join radius
        self.s0 = 1.0
        ref = self.solve(np.zeros(K), 0.0, 0.0, 0.0)
        self.s0 = float(np.interp(np.log(1e-2), self.lx, ref["s_r"]))

    def lookup(self, R):
        """Interpolation index and weight of radii R [arcmin] on the projected grid (linear in ln R); fixed per star."""
        lR = np.log(np.clip(R, self.R[0], self.R[-1]))
        j = np.clip(np.searchsorted(self.lR, lR) - 1, 0, len(self.R) - 2)
        return j, (lR - self.lR[j]) / (self.lR[j + 1] - self.lR[j]), R <= self.R[-1]

    def area_weights(self, Rg, wg):
        """Matrix W with W @ Sigma(grid) = int wg(R) Sigma(R) dln R over the grid Rg (trapezoid in ln R)."""
        j, a, ok = self.lookup(Rg)
        tw = np.zeros(len(Rg))
        d = np.diff(np.log(Rg))
        tw[:-1] += 0.5 * d
        tw[1:] += 0.5 * d
        W = np.zeros(len(self.R))
        np.add.at(W, j, tw * wg * (1 - a) * ok)
        np.add.at(W, j + 1, tw * wg * a * ok)
        return W

    def _cumint(self, y):
        """int_0^x y dx' on the grid (trapezoid in ln x, with y ~ x^3 below the first point)."""
        g = y * self.x
        c = np.concatenate([[g[0] / 3], 0.5 * (g[1:] + g[:-1]) * self.dl])
        return np.cumsum(c)

    def _revint(self, y):
        """int_x^edge y dx' on the grid (trapezoid in ln x)."""
        g = y * self.x
        c = np.concatenate([0.5 * (g[1:] + g[:-1]) * self.dl, [0.0]])
        return np.cumsum(c[::-1])[::-1]

    def solve(self, c, beta0, beta_inf, lxa, n=2.0, mu=0.0, mu_d=0.0, a_d=1.0, gc=1.75, k=1.0):
        """Moments of the model on the projected grid, per unit G M* / c (c = pc per arcmin).

        gc, k: slope and join-radius factor of the stellar cusp around the black hole (only if mu > 0).
        Returns dict: Sig (projected tracer density, normalised to unit total), s_los, s_R, s_T (dispersions squared in
        units of G M*/c, i.e. km^2/s^2 after multiplying by G M*/c), and the radial profiles nu, beta, m, s_r.
        """
        x = self.x
        lnu = self.lnu_ref + np.asarray(c, float) @ self.B
        if mu > 0:
            # stellar cusp around the black hole (T.53): nu -> nu [1 + (x/x_j)^(-2 gc)]^(1/2), slope gc inside the join
            # radius x_j = k G M_bh / sigma_0^2 = k mu / s0 [arcmin], with s0 the central sigma_r^2 of the reference model
            # without a black hole (fixed per cluster, so x_j grows smoothly from 0 with mu)
            lnu = lnu + 0.5 * np.log1p((x / (k * mu / self.s0)) ** (-2 * gc))
        nu = np.exp(lnu - lnu.max())
        m_st = self._cumint(4 * np.pi * x * x * nu)
        tot = m_st[-1]
        nu, m_st = nu / tot, m_st / tot
        m = m_st + mu
        if mu_d > 0:
            m = m + mu_d * x**3 / (x * x + a_d * a_d) ** 1.5
        y = (x / np.exp(lxa)) ** n
        beta = (beta0 + beta_inf * y) / (1 + y)
        lnf = 2 * beta0 * self.lx + (2 * (beta_inf - beta0) / n) * np.log1p(y)
        return self.moments(nu, m, beta, lnf)

    def moments(self, nu, m, beta, lnf=None):
        """Jeans solution and projections for given radial profiles on the grid x: tracer density nu, enclosed mass m
        (in units where the result is per G M*/c), anisotropy beta, and optionally ln f = int 2 beta / x dx (computed
        from beta by the trapezoid rule if not given). Used by solve() and by the validation against
        distribution-function models (tests/validate_jeans.py)."""
        x = self.x
        if lnf is None:
            lnf = np.concatenate([[2 * beta[0] * self.lx[0]], 2 * beta[0] * self.lx[0]
                                  + np.cumsum((beta[1:] + beta[:-1]) * self.dl)])
        p = _jeans_inward(lnf, nu * m / x, self.dl)  # nu sigma_r^2
        bp = beta * p
        Sig = self.P0 @ nu
        a0, b0, b2 = self.P0 @ p, self.P0 @ bp, self.P2 @ bp
        S = np.maximum(Sig, 1e-300)
        return dict(Sig=Sig, s_los=(a0 - b2) / S, s_R=(a0 - b0 + b2) / S, s_T=(a0 - b0) / S,
                    nu=nu, beta=beta, m=m, s_r=p / np.maximum(nu, 1e-300))
