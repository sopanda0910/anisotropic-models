"""Star-by-star likelihood of the fast Jeans model, with its exact gradient (THEORY §24).

The data see a Jeans model only through four curves on the projected grid R_j (gcdf.jeans.JeansGrid.R):
    V = (ln Sigma, ln s_R, ln s_T, ln s_los)
with s_R, s_T the proper-motion dispersions squared in (mas/yr)^2 and s_los the line-of-sight dispersion squared in
(km/s)^2. Each star's value is the linear interpolation of V in ln R between its two grid neighbours (weights fixed per
star). So the likelihood and its derivatives dlnL/dV are computed in one pass over the stars (numba kernels below),
and the gradient with respect to the model parameters theta is

    dlnL/dtheta = sum_j dlnL/dV_j . dV_j/dtheta,

where dV/dtheta comes from finite differences of the Jeans model itself (0.4 ms each), not of the likelihood.
The nuisance amounts that are maximised inside (Gaia cluster and field numbers, the cluster fraction of each HST and
LOS cell) do not add terms: at their maximum the likelihood is stationary in them (envelope theorem).

Terms (as in gcdf.freeform.Fit and scripts/joint_bh.py, with a Gaussian velocity distribution in place of the tables):
  Gaia     sum ln(N a_i + n b_i) - N G - n H,   a_i = Sigma(R_i) p_cl(u_i | R_i),  G = int c(R) Sigma dA,  H = int c dA
  HST/LOS  sum over cells of sum ln(e p_cl + (1 - e) b) - (logit e - 4)^2 / 18
  counts   sum ln Sigma(R_k) - n ln int_0^R_HST R^2 Sigma dln R
"""

import json
import numpy as np
from numba import njit, prange

from gcdf.jeans import JeansGrid, G_PC, PC_PER_ARCMIN_KPC, K_PM


@njit(parallel=True, cache=True)
def _pm_stars(j, a, u, C, lS, lR, lT):
    """For each star: ln[Sigma p_cl(u)] with p_cl a 2D Gaussian of variances exp(lR), exp(lT) (interpolated) plus the
    error covariance C = (cRR, cRT, cTT); and its derivatives with respect to the star's ln Sigma, ln s_R, ln s_T."""
    n = len(j)
    out = np.empty(n)
    dR = np.empty(n)
    dT = np.empty(n)
    for i in prange(n):
        w0, w1 = 1.0 - a[i], a[i]
        ls = w0 * lS[j[i]] + w1 * lS[j[i] + 1]
        sR = np.exp(w0 * lR[j[i]] + w1 * lR[j[i] + 1])
        sT = np.exp(w0 * lT[j[i]] + w1 * lT[j[i] + 1])
        A = sR + C[i, 0]
        B = C[i, 1]
        Cc = sT + C[i, 2]
        det = A * Cc - B * B
        x, y = u[i, 0], u[i, 1]
        q = (Cc * x * x - 2 * B * x * y + A * y * y) / det
        out[i] = ls - 0.5 * q - 0.5 * np.log(det) - np.log(2 * np.pi)
        # d ln p / dA = -0.5 dq/dA - 0.5 Cc/det,  dq/dA = y^2/det - q Cc/det  (and symmetrically for Cc)
        dA = -0.5 * (y * y / det - q * Cc / det) - 0.5 * Cc / det
        dC = -0.5 * (x * x / det - q * A / det) - 0.5 * A / det
        dR[i] = dA * sR
        dT[i] = dC * sT
    return out, dR, dT


@njit(cache=True)
def _los_stars(j, a, u, var, lz, fo, po):
    """For each star: ln p_cl(u) = ln[(1 - fo) N(u; s_los + var) + fo po] and its derivative w.r.t. the star's ln s_los."""
    n = len(j)
    out = np.empty(n)
    dz = np.empty(n)
    for i in range(n):
        s = np.exp((1.0 - a[i]) * lz[j[i]] + a[i] * lz[j[i] + 1])
        v = s + var[i]
        g = (1 - fo) * np.exp(-0.5 * u[i] * u[i] / v) / np.sqrt(2 * np.pi * v)
        p = g + fo * po[i]
        out[i] = np.log(p + 1e-300)
        dz[i] = g * (0.5 * u[i] * u[i] / (v * v) - 0.5 / v) * s / (p + 1e-300)
    return out, dz


def _logistic(t):
    return 1 / (1 + np.exp(-t))


class JeansLike:
    """Joint likelihood of one prepared data set (scripts/jeans_prep.py output) for the Jeans models of grid J."""

    def __init__(self, path, K=8, **grid):
        d = np.load(path)
        self.truth = json.loads(str(d["truth"]))
        self.D0, self.eD = float(d["D"]), float(d["eD"])
        self.J = J = JeansGrid(d["ref_r"], d["ref_rho"], K=K, **grid)
        self.nR = len(J.R)
        g = lambda k: np.ascontiguousarray(d[k])
        lk = lambda R: J.lookup(R)[:2]
        self.gj, self.ga = lk(g("gaia_R"))
        self.gu, self.gC, self.gb = g("gaia_u"), g("gaia_C"), g("gaia_b")
        self.Wc = J.area_weights(g("cnt_R"), g("cnt_w"))
        self.Hc = float(np.trapezoid(g("cnt_w"), np.log(g("cnt_R"))))
        self.hj, self.ha = lk(g("hst_R"))
        self.hu, self.hC, self.hb, self.hc = g("hst_u"), g("hst_C"), g("hst_b"), g("hst_cell")
        self.lj, self.la = lk(g("los_R"))
        self.lu, self.lv, self.lb, self.lc = g("los_u"), g("los_var"), g("los_b"), g("los_cell")
        self.lpo, self.lfo = g("los_po"), float(d["los_fo"])
        self.nj, self.na = lk(g("hst_count_R"))
        Rg = np.geomspace(J.R[0], float(d["R_HST"]), 400)
        self.Wh = J.area_weights(Rg, Rg * Rg)
        self.n_cnt = len(self.nj)
        self.n_gaia = len(self.gj)
        self._NN = None
        self._t = {"h": np.full(self.hc.max() + 1, 4.0), "l": np.full(self.lc.max() + 1, 4.0)}

    def _scatter(self, j, a, w):
        """Grid gradient from per-star derivatives w with respect to the star's interpolated value."""
        return np.bincount(j, w * (1 - a), self.nR) + np.bincount(j + 1, w * a, self.nR)

    def _cells(self, key, lp, b, c):
        """Profile each cell's cluster fraction; returns (ln L, d lnL / d ln p_cl of every star)."""
        t = self._t[key]
        n = len(t)
        pc = np.exp(lp)
        for _ in range(40):
            e = _logistic(t)
            L = e[c] * pc + (1 - e[c]) * b + 1e-300
            q = (pc - b) / L
            s1, s2 = np.bincount(c, q, n), np.bincount(c, q * q, n)
            de = e * (1 - e)
            gr = de * s1 - (t - 4) / 9
            he = -(de**2) * s2 + de * (1 - 2 * e) * s1 - 1 / 9
            step = -gr / np.minimum(he, -1e-6)
            t = t + np.clip(step, -2, 2)
            if np.max(np.abs(step)) < 1e-8:
                break
        self._t[key] = t
        e = _logistic(t)
        L = e[c] * pc + (1 - e[c]) * b + 1e-300
        return float(np.sum(np.log(L)) - np.sum((t - 4) ** 2) / 18), e[c] * pc / L

    def _poisson(self, la, b, G, H):
        """max over N, n of sum ln(N a + n b) - N G - n H, a = exp(la); returns (value, N, membership N a / L)."""
        m = la.max()
        a = np.exp(la - m)
        G = G * np.exp(-m)  # N a = (N e^m)(a e^-m): work with a scaled to max 1
        x = np.array([0.5 * len(a) / G, 0.5 * len(a) / H]) if self._NN is None else self._NN * np.array([np.exp(m), 1.0])
        f = -np.inf
        for _ in range(50):
            L = x[0] * a + x[1] * b + 1e-300
            f = np.sum(np.log(L)) - x[0] * G - x[1] * H
            ga, gb = a / L, b / L
            gr = np.array([ga.sum() - G, gb.sum() - H])
            Hm = -np.array([[ga @ ga, ga @ gb], [ga @ gb, gb @ gb]])
            step = -np.linalg.solve(Hm, gr)
            s = 1.0
            while True:
                xn = np.maximum(x + s * step, 1e-6 * x)
                Ln = xn[0] * a + xn[1] * b + 1e-300
                fn = np.sum(np.log(Ln)) - xn[0] * G - xn[1] * H
                if fn >= f - 1e-10 or s < 1e-8:
                    break
                s *= 0.5
            done = np.max(np.abs(xn - x) / x) < 1e-10
            x, f = xn, fn
            if done:
                break
        L = x[0] * a + x[1] * b + 1e-300
        self._NN = x * np.array([np.exp(-m), 1.0])
        return float(f), x[0] * np.exp(-m), x[0] * a / L

    def curves(self, m, lnM, lnD):
        """The four data-facing curves V (see module docstring) of Jeans model m (gcdf.jeans.JeansGrid.solve output)
        for stellar mass e^lnM [Msun] and distance e^lnD [kpc]."""
        D = np.exp(lnD)
        ls = np.log(G_PC / (PC_PER_ARCMIN_KPC * D)) + lnM  # ln of km^2/s^2 per model unit
        lk2 = 2 * np.log(K_PM * D)
        L = lambda y: np.log(np.maximum(y, 1e-300))
        return np.stack([L(m["Sig"]), L(m["s_R"]) + ls - lk2, L(m["s_T"]) + ls - lk2, L(m["s_los"]) + ls])

    def data(self, V, grad=True):
        """(ln L of all data for curves V, d lnL / dV of shape (4, nR))."""
        lS, lR, lT, lz = V
        gV = np.zeros_like(V)
        Sig = np.exp(lS)
        # Gaia
        la, dR, dT = _pm_stars(self.gj, self.ga, self.gu, self.gC, lS, lR, lT)
        G = float(self.Wc @ Sig)
        fg, N, w = self._poisson(la, self.gb, G, self.Hc)
        if grad:
            gV[0] += self._scatter(self.gj, self.ga, w) - N * self.Wc * Sig
            gV[1] += self._scatter(self.gj, self.ga, w * dR)
            gV[2] += self._scatter(self.gj, self.ga, w * dT)
        # HST proper motions (given position: the star's Sigma cancels)
        lh, hR, hT = _pm_stars(self.hj, self.ha, self.hu, self.hC, np.zeros(self.nR), lR, lT)
        fh, wh = self._cells("h", lh, self.hb, self.hc)
        if grad:
            gV[1] += self._scatter(self.hj, self.ha, wh * hR)
            gV[2] += self._scatter(self.hj, self.ha, wh * hT)
        # LOS
        ll, dz = _los_stars(self.lj, self.la, self.lu, self.lv, lz, self.lfo, self.lpo)
        fl, wl = self._cells("l", ll, self.lb, self.lc)
        if grad:
            gV[3] += self._scatter(self.lj, self.la, wl * dz)
        # HST counts
        I = float(self.Wh @ Sig)
        lc = lS[self.nj] * (1 - self.na) + lS[self.nj + 1] * self.na
        fc = float(lc.sum() - self.n_cnt * np.log(I))
        if grad:
            gV[0] += self._scatter(self.nj, self.na, np.ones(self.n_cnt)) - self.n_cnt * self.Wh * Sig / I
        return fg + fh + fl + fc, gV, dict(gaia=fg, hst=fh, los=fl, counts=fc)
