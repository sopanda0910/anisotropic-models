"""Projected velocity distributions of a spherical, non-rotating f(E, L) (THEORY §12.2).

The quantity a per-star likelihood needs is the full distribution of the three observable
velocity components at a given projected radius R:

    P(v_R, v_T, v_z | R) = (1/Sigma(R)) * Integral dz  f(E, L),                       (T.35)

with z along the line of sight, (v_R, v_T) the sky-plane components (radial and tangential
with respect to the cluster centre) and v_z the line-of-sight velocity. At the sky point
(R, 0) and depth z, with r = (R, 0, z) and v = (v_R, v_T, v_z):

    E   = |v|^2/2 + Phi(sqrt(R^2 + z^2)),
    L^2 = |r x v|^2 = (R^2 + z^2) v_T^2 + (z v_R - R v_z)^2.

The integral over z is done at the centres of a regular 3D velocity grid (cells of side
2 V_R/n, V_R = escape speed at radius R, the largest speed any star seen at R can have), so
each table entry is the probability mass of a cell; marginals (PM-only, LOS-only) are sums
over grid axes. Sigma(R) = Integral dz rho(r) comes out of the same sums.

Accuracy: midpoint rule in each velocity dimension, error ~ (cell/sigma)^2/24 in the
variance (~0.3% for n = 33 at the centre of a King model). z uses Gauss-Legendre in
t = asinh(z/R) (dense near the plane of the sky, logarithmic far from it), both signs of z.

Rotation is not handled here (the VDF of an inclined rotator depends on position angle);
see THEORY §12.2 for the plan.
"""
import numpy as np


# Table resolution for fits. At fixed parameters, lnL of the M4 King fits moved by 2-21 between
# nR = 36 and 120 and by 4-9 between n = 34 and 50 (audit 2026-12-12): too much for comparing
# model shapes. nR also sets the size of the kinks in lnL(r0) at the radial nodes.
TABLE_NR, TABLE_NV = 120, 50


class VDFTable:
    """Projected velocity-distribution tables of a spherical model on a grid of R.

    Attributes (model units):
      R      (nR,)          projected radii
      V      (nR,)          half-width of the velocity grid at each R (local escape speed)
      n                     cells per velocity dimension
      P3     (nR, n, n, n)  probability mass per cell, axes (v_R, v_T, v_z), sums to 1
      Sigma  (nR,)          surface density (same units as model rho * length)
      pm     (nR, n, n)     marginal of (v_R, v_T)
      los    (nR, n)        marginal of v_z
      mom    dict of projected moments from the tables (checks): sR2, sT2, sz2, kR, kT, kz
    """

    def edges(self, j):
        return np.linspace(-self.V[j], self.V[j], self.n + 1)

    def centres(self, j):
        e = self.edges(j)
        return 0.5 * (e[1:] + e[:-1])


def _gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w


def vdf_table(model, R=None, n=34, nz=48, nR=36, R_min_frac=1e-3, R_max_frac=0.98,
              keep3=True, df=None):
    """Build VDFTable for a solved spherical model (Mode2Model / ComponentView).

    model: needs .pot (phi(r)), .r_t, .df (unless df is given), .r (grid; for R defaults).
    R: projected radii; default log-spaced from R_min_frac*r_t to R_max_frac*r_t.
    n: velocity cells per dimension. Keep it EVEN: with odd n a cell centre sits at v = 0,
       where L can vanish exactly, and DFs with an integrable L -> 0 singularity (L^(-2 beta),
       beta > 0) then give infinite cells (seen for the pure beta(E) family).
    """
    df = df if df is not None else model.df
    pot = model.pot
    rt = float(getattr(model, "r_edge", model.r_t))   # outer edge (beyond r_t for escaper models)
    if R is None:
        R = np.geomspace(R_min_frac * rt, R_max_frac * rt, nR)
    R = np.asarray(R, float)
    tq, wq = _gl(nz)
    T = VDFTable()
    T.R, T.n = R, n
    T.V = np.sqrt(np.maximum(2 * (df.E_max - pot.phi(R)), 0.0))
    nR_ = R.size
    T.P3 = np.zeros((nR_, n, n, n)) if keep3 else None
    T.pm = np.zeros((nR_, n, n))
    T.los = np.zeros((nR_, n))
    T.Sigma = np.zeros(nR_)
    mom = {k: np.zeros(nR_) for k in ("sR2", "sT2", "sz2", "kR", "kT", "kz")}
    for j, Rj in enumerate(R):
        V = T.V[j]
        if V <= 0:
            continue
        zmax = np.sqrt(max(rt * rt - Rj * Rj, 0.0))
        tmax = np.arcsinh(zmax / Rj)
        t = tq * tmax
        z = Rj * np.sinh(t)
        wz = wq * tmax * Rj * np.cosh(t)                    # dz = R cosh t dt
        c = T.centres(j)
        dv3 = (2 * V / n) ** 3
        # Without rotation, and with both signs of z summed, P is even in each velocity component:
        # for even n only the positive octant is computed and then mirrored (8x less work).
        cc = c[n // 2:] if n % 2 == 0 else c
        vR, vT, vz = np.meshgrid(cc, cc, cc, indexing="ij")
        v2 = vR * vR + vT * vT + vz * vz
        P = np.zeros(v2.shape)
        for zk, wk in zip(z, wz):
            r2 = Rj * Rj + zk * zk
            phi = float(pot.phi(np.sqrt(r2)))
            E = 0.5 * v2 + phi
            ok = E < df.E_max
            if not ok.any():
                continue
            # both signs of z: L^2 = r^2 vT^2 + (z vR - R vz)^2, and z -> -z
            for s in (1.0, -1.0):
                L = np.sqrt(r2 * vT[ok] ** 2 + (s * zk * vR[ok] - Rj * vz[ok]) ** 2)
                P[ok] += wk * df(E[ok], L)
        if n % 2 == 0:
            for ax in range(3):
                P = np.concatenate([np.flip(P, ax), P], axis=ax)
        P *= dv3
        S = P.sum()
        T.Sigma[j] = S
        if S <= 0:
            continue
        P /= S
        if keep3:
            T.P3[j] = P
        T.pm[j] = P.sum(axis=2)
        T.los[j] = P.sum(axis=(0, 1))
        for key, ax, vv in (("R", (1, 2), c), ("T", (0, 2), c), ("z", (0, 1), c)):
            m1 = P.sum(axis=ax)
            s2 = (m1 * vv**2).sum()
            m4 = (m1 * vv**4).sum()
            mom["s" + key + "2"][j] = s2
            mom["k" + key][j] = m4 / s2**2 - 3 if s2 > 0 else np.nan
    T.mom = mom
    return T
