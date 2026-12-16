"""Compiled kernels for the per-star likelihood (THEORY §12.2, "Speed").

Same quantities as p_cluster_pm / p_cluster_los / field_logpdf_gaia in gcdf/likelihood.py (which
stay as the reference implementation, see tests/validate_fastlike.py), plus their derivatives.

Why it is fast:
1. Only velocity cells within NSIG sigma of the star are summed. The Gaussian is factored as
   N(dx; a) N(dy | dx), so each table row has its own short range in dy. NSIG = 10 leaves out
   less than exp(-50) of the peak; field stars far from the cluster cost nothing.
2. Along a row the cells are equally spaced, so exp(-t^2/2c) follows from a two-term
   multiplicative recurrence: one exponential per row instead of one per cell.
3. numba, parallel over stars.
4. All derivatives are combinations of the moments sum w, sum w delta, sum w delta delta^T of the
   cell weights w = M N(delta; S), so they cost little more than the value itself:
     d ln k :  mu -> mu/k, blob variance -> /k^2     (k = 4.7405 d / v0, or 1/v0 for LOS)
     d ln s :  S = s^2 C + f^2 + blob variance
     d ln r0:  the linear interpolation in ln R between the two table radii.
"""
import numpy as np
from numba import njit, prange, set_num_threads, config

NSIG = 10.0     # 6 changes single extreme stars by ~0.1 in lnL, 8 by 1e-6, 10 by < 1e-8
MAX_THREADS = config.NUMBA_NUM_THREADS


@njit(cache=True, fastmath=True)
def _pm_node(M, V, n, k, u0, u1, C0, C1, C2, sc2, f2, nsig, deriv):
    """Value and (d/dlnk, d/dlns) of p = sum_cells M N(u - c/k; S) for one star and one node."""
    h = 2.0 * V / (n * k)
    if h <= 0.0:
        return 0.0, 0.0, 0.0
    add = h * h / 12.0
    ca, cb, cc = C0 * sc2, C1 * sc2, C2 * sc2
    a, b, c = ca + f2 + add, cb, cc + f2 + add
    beta = b / a
    cy = c - b * beta
    lo = -V / k + 0.5 * h                     # centre of cell 0
    wx, wy = nsig * np.sqrt(a), nsig * np.sqrt(cy)
    i0 = max(0, int(np.ceil((u0 - wx - lo) / h)))
    i1 = min(n - 1, int(np.floor((u0 + wx - lo) / h)))
    m0 = mx = my = mxx = mxy = myy = 0.0
    q = np.exp(-h * h / cy)
    for i in range(i0, i1 + 1):
        dx = u0 - (lo + i * h)
        bx = beta * dx
        y0 = u1 - bx
        j0 = max(0, int(np.ceil((y0 - wy - lo) / h)))
        j1 = min(n - 1, int(np.floor((y0 + wy - lo) / h)))
        if j1 < j0:
            continue
        t = lo + j0 * h - y0
        g = np.exp(-0.5 * t * t / cy)
        r = np.exp(-(t * h + 0.5 * h * h) / cy)
        S0 = S1 = S2 = 0.0
        if deriv:
            for j in range(j0, j1 + 1):
                w = M[i, j] * g
                S0 += w
                S1 += w * t
                S2 += w * t * t
                g *= r
                r *= q
                t += h
        else:
            for j in range(j0, j1 + 1):
                S0 += M[i, j] * g
                g *= r
                r *= q
        gx = np.exp(-0.5 * dx * dx / a)
        m0 += gx * S0
        if deriv:
            sy = bx * S0 - S1                 # sum w dy,   dy = u1 - y = bx - t
            mx += gx * dx * S0
            my += gx * sy
            mxx += gx * dx * dx * S0
            mxy += gx * dx * sy
            myy += gx * (bx * bx * S0 - 2.0 * bx * S1 + S2)
    det = a * cy
    nrm = 1.0 / (2.0 * np.pi * np.sqrt(det))
    if not deriv:
        return nrm * m0, 0.0, 0.0
    ia, ib, ic = c / det, -b / det, a / det   # S^-1
    # Z = S^-1 <dd^T> S^-1
    p00, p01 = ia * mxx + ib * mxy, ia * mxy + ib * myy
    p10, p11 = ib * mxx + ic * mxy, ib * mxy + ic * myy
    z00, z01, z11 = p00 * ia + p01 * ib, p00 * ib + p01 * ic, p10 * ib + p11 * ic
    dk = -(u0 * (ia * mx + ib * my) + u1 * (ib * mx + ic * my)) + (ia * mxx + 2.0 * ib * mxy + ic * myy)
    dk -= add * (z00 + z11 - m0 * (ia + ic))
    ds = ca * z00 + 2.0 * cb * z01 + cc * z11 - m0 * (ia * ca + 2.0 * ib * cb + ic * cc)
    return nrm * m0, nrm * dk, nrm * ds


@njit(parallel=True, cache=True)
def pm_kernel(PM, V, lT, k, lRm, u, C, sc2, f2, nsig, deriv):
    """p_cl(u | R) for PM stars, and dp/dln r0, dp/dln k, dp/dln s (zeros if not deriv).
    PM (nR, n, n), V (nR,), lT = ln(table radii); lRm = ln(R/r0); sc2 (N,) squared error scales."""
    N, nR, n = len(lRm), len(lT), PM.shape[1]
    out = np.zeros((N, 4))
    for i in prange(N):
        if lRm[i] > lT[nR - 1]:
            continue
        j = min(max(np.searchsorted(lT, lRm[i]) - 1, 0), nR - 2)
        dl = lT[j + 1] - lT[j]
        w = min(max((lRm[i] - lT[j]) / dl, 0.0), 1.0)
        p1 = p2 = k1 = k2 = s1 = s2 = 0.0
        interior = 0.0 < w < 1.0
        if w < 1.0:
            p1, k1, s1 = _pm_node(PM[j], V[j], n, k, u[i, 0], u[i, 1], C[i, 0], C[i, 1], C[i, 2],
                                  sc2[i], f2, nsig, deriv)
        if w > 0.0:
            p2, k2, s2 = _pm_node(PM[j + 1], V[j + 1], n, k, u[i, 0], u[i, 1], C[i, 0], C[i, 1],
                                  C[i, 2], sc2[i], f2, nsig, deriv)
        out[i, 0] = (1 - w) * p1 + w * p2
        if deriv:
            out[i, 1] = -(p2 - p1) / dl if interior else 0.0
            out[i, 2] = (1 - w) * k1 + w * k2
            out[i, 3] = (1 - w) * s1 + w * s2
    return out


@njit(parallel=True, cache=True)
def los_kernel(L, V, lT, k, lRm, u, vs, f2):
    """p_cl for LOS stars and dp/dln r0, dp/dln k, dp/dln s, dp/ddv (zero-point offset dv,
    u = u_obs - dv). vs (N,) = s^2 e^2; all cells are summed (cheap in 1D)."""
    N, nR, n = len(lRm), len(lT), L.shape[1]
    out = np.zeros((N, 5))
    for i in prange(N):
        if lRm[i] > lT[nR - 1]:
            continue
        j = min(max(np.searchsorted(lT, lRm[i]) - 1, 0), nR - 2)
        dl = lT[j + 1] - lT[j]
        w = min(max((lRm[i] - lT[j]) / dl, 0.0), 1.0)
        for side in range(2):
            wt = w if side else 1.0 - w
            jj = j + side
            h = 2.0 * V[jj] / (n * k)
            if h <= 0.0:
                continue
            add = h * h / 12.0
            S = vs[i] + f2 + add
            m0 = m1 = m2 = 0.0
            for c in range(n):
                d = u[i] - (-V[jj] / k + (c + 0.5) * h)
                g = L[jj, c] * np.exp(-0.5 * d * d / S)
                m0 += g
                m1 += g * d
                m2 += g * d * d
            nrm = 1.0 / np.sqrt(2.0 * np.pi * S)
            z = m2 / S**2 - m0 / S
            out[i, 0] += wt * nrm * m0
            if 0.0 < w < 1.0:
                out[i, 1] += (-1.0 if side else 1.0) * nrm * m0 / dl
            out[i, 2] += wt * nrm * (-(u[i] * m1 - m2) / S - add * z)
            out[i, 3] += wt * nrm * vs[i] * z
            out[i, 4] += wt * nrm * m1 / S
    return out


@njit(parallel=True, cache=True)
def field_kernel(ux, uy, Cxy, sc2, f2, m, T, lW):
    """ln p_field of the Gaia PM field mixture and d/dln s. lW (N, K) = ln weights."""
    N, K = len(ux), len(m)
    out = np.zeros((N, 2))
    for i in prange(N):
        ca, cb, cc = Cxy[i, 0] * sc2[i], Cxy[i, 1] * sc2[i], Cxy[i, 2] * sc2[i]
        lk, dk = np.empty(K), np.empty(K)
        mx = -np.inf
        for q in range(K):
            a, b, c = ca + f2 + T[q, 0, 0], cb + T[q, 0, 1], cc + f2 + T[q, 1, 1]
            det = a * c - b * b
            dx, dy = ux[i] - m[q, 0], uy[i] - m[q, 1]
            z0, z1 = (c * dx - b * dy) / det, (a * dy - b * dx) / det
            lk[q] = -0.5 * (dx * z0 + dy * z1) - np.log(2 * np.pi) - 0.5 * np.log(det) + lW[i, q]
            dk[q] = ca * z0 * z0 + 2 * cb * z0 * z1 + cc * z1 * z1 - (c * ca - 2 * b * cb + a * cc) / det
            mx = max(mx, lk[q])
        s = d = 0.0
        for q in range(K):
            e = np.exp(lk[q] - mx)
            s += e
            d += e * dk[q]
        out[i, 0], out[i, 1] = mx + np.log(s), d / s
    return out
