"""Free-form distribution function at fixed potential (THEORY §19).

    f(E, L) = f0(E) * sum_jk w_jk B_j(ln r_c(E)) C_k(kappa),    kappa = L / L_c(E),   w_jk > 0

f0 is the isotropic DF of the reference density in the reference potential (so w = const returns the reference
model exactly), B_j and C_k are linear hat functions: f is piecewise bilinear in (ln r_c, kappa) times f0, and
non-negative by construction. r_c(E), L_c(E): circular orbit of energy E. The potential (with a black hole, if any)
and the scales r0, v0, d are fixed during a fit; they are scanned outside.

Penalised maximum likelihood over ln w, the field density and the cluster fractions of the HST and LOS cells:
    lnL - lam_E/2 sum (second differences of ln w along E)^2 - lam_k/2 sum (first differences along kappa)^2
        - 1/2 sum_R [ln Sigma_f / Sigma_0 - mean(2-6')]^2 / sig_in^2        for R inside the star counts
The penalties pull towards a smooth, isotropic f; lam_E and lam_k are set by cross-validation, never by hand. The
last term is the brief's "fixed density" where there are no star counts (R < ~2'); outside, the counts (T.37) fix it.
"""

import copy
import numpy as np
from numba import njit, prange
from scipy.optimize import minimize

from . import likelihood as LK
from .vdf import VDFTable


@njit(cache=True, fastmath=True)
def _basis(y, lL2, y0, dy, lrc, lLc, lf0, xn, kn, idx, val):
    """indices and values of the 4 non-zero components at ln eps = y, ln L^2 = lL2"""
    t = (y - y0) / dy
    i = int(t)
    i = 0 if i < 0 else (len(lrc) - 2 if i > len(lrc) - 2 else i)
    a = min(max(t - i, 0.0), 1.0)
    x = lrc[i] + a * (lrc[i + 1] - lrc[i])
    f0 = np.exp(lf0[i] + a * (lf0[i + 1] - lf0[i]))
    kap = min(np.exp(0.5 * lL2 - (lLc[i] + a * (lLc[i + 1] - lLc[i]))), 1.0)
    j = min(max(np.searchsorted(xn, x) - 1, 0), len(xn) - 2)
    b = min(max((x - xn[j]) / (xn[j + 1] - xn[j]), 0.0), 1.0)
    k = min(max(np.searchsorted(kn, kap) - 1, 0), len(kn) - 2)
    c = min(max((kap - kn[k]) / (kn[k + 1] - kn[k]), 0.0), 1.0)
    nk = len(kn)
    idx[0], idx[1], idx[2], idx[3] = j * nk + k, j * nk + k + 1, (j + 1) * nk + k, (j + 1) * nk + k + 1
    val[0], val[1], val[2], val[3] = f0 * (1 - b) * (1 - c), f0 * (1 - b) * c, f0 * b * (1 - c), f0 * b * c


@njit(parallel=True, cache=True)
def _tables(R, V, z, wz, psi, n, y0, dy, lrc, lLc, lf0, xn, kn, Ecut, qA, ieta2):
    """pm (nR, h, h, K) and los (nR, h, K): cell masses in the positive quadrant, h = n/2. psi = E_max - Phi.
    qA > 0: one more component at the end, the escaper tail qA t(eps) (gcdf.escapers), down to eps = -Ecut."""
    h, Kt, nR = n // 2, len(xn) * len(kn), len(R)
    K = Kt + (1 if qA > 0 else 0)
    pm, los = np.zeros((nR, h, h, K)), np.zeros((nR, h, K))
    for q in prange(nR):
        idx, val = np.zeros(4, np.int64), np.zeros(4)
        dv = 2 * V[q] / n
        for m in range(z.shape[1]):
            r2, zz = R[q] ** 2 + z[q, m] ** 2, z[q, m]
            for a in range(h):
                vR = (a + 0.5) * dv
                for b in range(h):
                    vT = (b + 0.5) * dv
                    for c in range(h):
                        vz = (c + 0.5) * dv
                        eps = psi[q, m] - 0.5 * (vR * vR + vT * vT + vz * vz)
                        if eps <= -Ecut:
                            break
                        if qA > 0:
                            g = qA * (1 + eps * ieta2 if eps > 0 else np.exp(eps * ieta2)) * wz[q, m] * dv**3
                            pm[q, a, b, Kt] += 4 * g  # both signs of v_z and of z
                            los[q, c, Kt] += 8 * g
                        if eps <= 0:
                            continue
                        y = np.log(eps)
                        for s in (1.0, -1.0):
                            L2 = r2 * vT * vT + (s * zz * vR - R[q] * vz) ** 2
                            _basis(y, np.log(L2 + 1e-300), y0, dy, lrc, lLc, lf0, xn, kn, idx, val)
                            for e in range(4):
                                g = val[e] * wz[q, m] * dv**3
                                pm[q, a, b, idx[e]] += 2 * g  # both signs of v_z
                                los[q, c, idx[e]] += 4 * g  # all signs of v_R, v_T
    return pm, los


@njit(parallel=True, cache=True)
def _pm_stars(pm, V, lT, k, lR, u, C, nsig):
    """sum over cells of pm[..., K] N(u - v/k; C): (N, K), linear in ln R between nodes"""
    N, nR, h, K = len(lR), len(lT), pm.shape[1], pm.shape[3]
    out = np.zeros((N, K))
    for i in prange(N):
        if lR[i] > lT[nR - 1]:
            continue
        j = min(max(np.searchsorted(lT, lR[i]) - 1, 0), nR - 2)
        w = min(max((lR[i] - lT[j]) / (lT[j + 1] - lT[j]), 0.0), 1.0)
        # the two tabulated radii on either side of the star
        for side in range(2):
            wt = w if side else 1.0 - w
            if wt <= 0:
                continue
            q = j + side
            hh = V[q] / (h * k)
            # star's error covariance in model velocity units, widened by the variance of a uniform velocity cell
            a, b, c = C[i, 0] + hh * hh / 12, C[i, 1], C[i, 2] + hh * hh / 12
            beta = b / a
            cy = c - b * beta
            nrm = wt / (2 * np.pi * np.sqrt(a * cy))
            wx, wy = nsig * np.sqrt(a), nsig * np.sqrt(cy)
            lo = -h * hh + 0.5 * hh
            # loop only over velocity cells within nsig error widths of the star
            i0, i1 = max(0, int(np.ceil((u[i, 0] - wx - lo) / hh))), min(
                2 * h - 1, int(np.floor((u[i, 0] + wx - lo) / hh))
            )
            for p in range(i0, i1 + 1):
                dx = u[i, 0] - (lo + p * hh)
                gx = nrm * np.exp(-0.5 * dx * dx / a)
                y0 = u[i, 1] - beta * dx
                j0, j1 = max(0, int(np.ceil((y0 - wy - lo) / hh))), min(
                    2 * h - 1, int(np.floor((y0 + wy - lo) / hh))
                )
                pa = p - h if p >= h else h - 1 - p
                for r in range(j0, j1 + 1):
                    t = lo + r * hh - y0
                    g = gx * np.exp(-0.5 * t * t / cy)
                    ra = r - h if r >= h else h - 1 - r
                    for e in range(K):
                        out[i, e] += g * pm[q, pa, ra, e]
    return out


class FreeForm:
    """Tiles for one potential. model: object with .pot, .df(E, L) isotropic, .r_t, .df.E_max."""

    def __init__(
        self, model, nE=12, kap=(0.0, 0.35, 0.6, 0.8, 1.0), rc_min=0.1, n=40, nR=70, nz=48, R_min=2e-3
    ):
        pot, self.model = model.pot, model
        self.E_max, rt = float(model.df.E_max), float(model.r_t)
        self.xn, self.kn = np.log(np.geomspace(rc_min, 0.85 * rt, nE)), np.array(kap, float)
        self.Kt = nE * len(kap)  # bound tiles
        Ecut, rout = float(getattr(model, "E_cut", 0.0)), float(getattr(model, "r_edge", rt))
        qA = float(getattr(model, "q", 0.0)) * float(getattr(model, "A", 0.0))
        self.K = self.Kt + (qA > 0)
        # radius r_c(E) and angular momentum L_c(E) of circular orbits, tabulated in ln(binding energy)
        r = np.geomspace(max(pot.r[0] * 10, 1e-5), rt, 6000)  # E, L_c of circular orbits
        Lc, Ec = np.sqrt(pot.mass(r) * r), pot.phi(r) + pot.mass(r) / (2 * r)
        ok = Ec < self.E_max
        le = np.log(self.E_max - Ec[ok])[::-1]
        self.y = np.linspace(le[0] - 8.0, le[-1], 6000)
        self.lrc = np.interp(self.y, le, np.log(r[ok])[::-1])
        self.lLc = np.interp(self.y, le, np.log(Lc[ok])[::-1])
        self.lf0 = (
            np.log(np.maximum(model.df(self.E_max - np.exp(self.y), np.zeros(6000)), 1e-300))
            if not hasattr(model, "f_bound")
            else np.log(np.maximum(model.f_bound(np.exp(self.y)), 1e-300))
        )
        # projected radii; line of sight sampled with z = R sinh t
        R = np.geomspace(R_min, 0.98 * rout, nR)
        self.R, self.n = R, n
        self.V = np.sqrt(2 * (self.E_max + Ecut - pot.phi(R)))
        x, w = np.polynomial.legendre.leggauss(nz)
        tm = np.arcsinh(np.sqrt(rout**2 - R**2) / R)
        t = 0.5 * (x + 1)[None] * tm[:, None]
        z, wz = R[:, None] * np.sinh(t), 0.5 * w[None] * tm[:, None] * R[:, None] * np.cosh(t)
        psi = self.E_max - pot.phi(np.sqrt(R[:, None] ** 2 + z**2))
        pm, los = _tables(
            R,
            self.V,
            z,
            wz,
            psi,
            n,
            self.y[0],
            self.y[1] - self.y[0],
            self.lrc,
            self.lLc,
            self.lf0,
            self.xn,
            self.kn,
            Ecut,
            qA,
            1 / float(getattr(model, "eta", 1.0)) ** 2,
        )
        # surface density of each tile, and tables relative to the reference surface density
        self.S = 4 * pm.sum((1, 2))  # (nR, K)
        self.S0 = self.S.sum(1)
        self.pm, self.los = pm / self.S0[:, None, None, None], los / self.S0[:, None, None]
        xx = np.geomspace(R[0], R[-1], 2000)
        s = np.exp(np.interp(np.log(xx), np.log(R), np.log(self.S0)))
        self.M2d = np.trapezoid(2 * np.pi * xx * xx * s, np.log(xx)) + np.pi * R[0] ** 2 * self.S0[0]

    def sig(self, Rm):
        """(N, K) surface density of the tiles, same interpolation as the stars' tables"""
        lR = np.log(np.maximum(Rm, self.R[0]))
        lT = np.log(self.R)
        s0 = np.exp(np.interp(lR, lT, np.log(self.S0)))
        j = np.clip(np.searchsorted(lT, lR) - 1, 0, len(lT) - 2)
        w = np.clip((lR - lT[j]) / (lT[j + 1] - lT[j]), 0, 1)[:, None]
        q = self.S / self.S0[:, None]
        return np.where((Rm <= self.R[-1])[:, None], s0[:, None] * ((1 - w) * q[j] + w * q[j + 1]), 0.0)

    def collapse(self, w):
        """the same model as ONE component, sum_j w_j tile_j: ln L at fixed weights without the other K - 1 (fast gradients in the scales)"""
        c = copy.copy(self)
        c.K = c.Kt = 1
        c.xn, c.kn = np.arange(1.0), np.arange(1.0)
        c.pm, c.los, c.S = (
            np.ascontiguousarray((self.pm @ w)[..., None]),
            (self.los @ w)[..., None],
            (self.S @ w)[:, None],
        )
        return c

    def table(self, w):
        """VDFTable of f with weights w, usable with every tool of gcdf.likelihood"""
        T = VDFTable()
        T.R, T.n, T.V, T.P3 = self.R, self.n, self.V, None
        q, l = self.pm @ w, self.los @ w
        pm = np.concatenate([q[:, ::-1], q], 1)
        pm = np.concatenate([pm[:, :, ::-1], pm], 2)
        lo = np.concatenate([l[:, ::-1], l], 1)
        T.pm, T.los = pm / pm.sum((1, 2), keepdims=True), lo / lo.sum(1, keepdims=True)
        T.Sigma = self.S @ w
        c = np.stack([T.centres(j) for j in range(len(self.R))])
        T.mom = dict(
            sR2=(T.pm.sum(2) * c**2).sum(1), sT2=(T.pm.sum(1) * c**2).sum(1), sz2=(T.los * c**2).sum(1)
        )
        return T

    def unbound(self, w):
        """number fraction of stars with E > Phi(r_crit)"""
        x = np.log(self.R)
        M = (
            np.trapezoid(2 * np.pi * self.R[:, None] ** 2 * self.S, x, axis=0)
            + np.pi * self.R[0] ** 2 * self.S[0]
        )
        return float(w[-1] * self.model.M_unb / (M @ w)) if self.K > self.Kt else 0.0

    def df(self, w):
        """the bound part (tiles) only"""
        w = np.asarray(w)[: self.Kt]
        W, me = np.asarray(w).reshape(len(self.xn), len(self.kn)), self

        class F:
            """Callable f(E, L), bilinear in (ln r_c, circularity) and multiplied by f0(E)."""
            E_max = me.E_max

            def __call__(self, E, L):
                eps = me.E_max - np.asarray(E, float)
                y = np.log(np.maximum(eps, 1e-300))
                x, kp = np.interp(y, me.y, me.lrc), np.minimum(
                    np.asarray(L) / np.exp(np.interp(y, me.y, me.lLc)), 1
                )
                j, k = (
                    np.clip(np.searchsorted(g, v) - 1, 0, len(g) - 2) for g, v in ((me.xn, x), (me.kn, kp))
                )
                b = np.clip((x - me.xn[j]) / (me.xn[j + 1] - me.xn[j]), 0, 1)
                c = np.clip((kp - me.kn[k]) / (me.kn[k + 1] - me.kn[k]), 0, 1)
                g = (1 - b) * ((1 - c) * W[j, k] + c * W[j, k + 1]) + b * (
                    (1 - c) * W[j + 1, k] + c * W[j + 1, k + 1]
                )
                return np.where(eps > 0, np.exp(np.interp(y, me.y, me.lf0)) * g, 0.0)

        return F()


class Fit:
    """Penalised likelihood of unsplit data (load_stars(..., positions=True)) for one FreeForm and fixed scales."""

    def __init__(self, ff, data, best, sig_in=0.05):
        self.ff, self.data, self.best = ff, data, best
        r0, k = best["r0"], LK.K_PM * best["d"] / best["v0"]
        e = dict(LK.DEFAULT_ERR, **{q: v for q, v in best.items() if q in LK.ERR_KEYS})
        nrm = 1 / (ff.M2d * r0**2)
        lT = np.log(ff.R)
        self.D = {}
        # for each star: A = probability density under each tile, b = under the field
        for key, s in data.sets.items():
            Rm = s["R"] / r0
            lR = np.log(Rm)
            s0 = np.exp(np.interp(lR, lT, np.log(ff.S0))) * nrm
            if s["kind"] == "pm":
                sc, fl = np.full(len(Rm), e[f"s_{key}"]), e[f"f_{key}"]
                if key == "gaia":
                    sc = sc * (1 + e["c_gaia"] * np.exp(-s["R"] / e["R_gaia"]))
                C = s["C"] * sc[:, None] ** 2 + np.array([fl**2, 0, fl**2])
                A = _pm_stars(ff.pm, ff.V, lT, k, lR, s["u"], C, 7.0) * s0[:, None]
                lf = LK._field_fast(s, sc, fl)[:, 0] if "field" in s else s["logLf"]
                d = dict(A=A, b=np.exp(lf), fo=0.0)
            else:
                s4 = e["s_los"] if e["s_los_g4"] is None else e["s_los_g4"]
                var = np.where(s["src"] == "G4", s4, e["s_los"]) ** 2 * s["C"] + e["f_los"] ** 2
                u = s["u"] - e["dv_los"]
                h = ff.n // 2
                j = np.clip(np.searchsorted(lT, lR) - 1, 0, len(lT) - 2)
                w = np.clip((lR - lT[j]) / (lT[j + 1] - lT[j]), 0, 1)
                A = np.zeros((len(u), ff.K))
                for q, wt in ((j, 1 - w), (j + 1, w)):
                    dv = ff.V[q] / h * best["v0"]
                    s2 = var + dv**2 / 12
                    for a in range(h):
                        c = (a + 0.5) * dv
                        g = (np.exp(-0.5 * (u - c) ** 2 / s2) + np.exp(-0.5 * (u + c) ** 2 / s2)) / np.sqrt(
                            2 * np.pi * s2
                        )
                        A += (wt * g)[:, None] * ff.los[q, a]
                A *= (s0 * (Rm <= ff.R[-1]))[:, None]
                so, sf = e["v_out_los"] ** 2 + var, s["vfield"] ** 2 + var
                fo = e["f_out_los"]
                d = dict(
                    A=A,
                    b=np.exp(-0.5 * u**2 / sf) / np.sqrt(2 * np.pi * sf),
                    fo=fo,
                    po=np.exp(-0.5 * u**2 / so) / np.sqrt(2 * np.pi * so),
                )
            if s.get("pos") is not None:
                R = np.geomspace(s["pos"]["Rmin"], s["pos"]["Rmax"], 600)
                c = 2 * np.pi * R * R * LK._completeness_at(s["pos"], R)
                d.update(
                    G=np.trapezoid(c[:, None] * ff.sig(R / r0) * nrm, np.log(R), axis=0),
                    H=np.trapezoid(c, np.log(R)),
                )
            else:
                d.update(S=ff.sig(Rm) * nrm, cell=s["cell"], nc=s["n_cell"])
            self.D[key] = d
        # sets without a count model (HST, LOS) have a free cluster fraction in each cell instead
        self.cells = [k for k in self.D if "G" not in self.D[k]]
        self.nc = [self.D[k]["nc"] for k in self.cells]
        # density constraint at small R, where there are no counts, relative to the mean at 2-6 arcmin
        Rin = np.array([0.05, 0.2, 0.5, 0.9, 1.3, 1.7])
        Rref = np.geomspace(2, 6, 6)
        q = lambda R: ff.sig(R / r0) / ff.sig(R / r0).sum(1, keepdims=True)
        self.Qi, self.Qr, self.sig_in = q(Rin), q(Rref), sig_in
        # smoothness penalties: second differences along energy, first differences along circularity
        nE, nk = len(ff.xn), len(ff.kn)
        I, J = np.eye(nE), np.eye(nk)
        dE, dk = np.diff(I, 2, axis=0), np.diff(J, axis=0) / np.sqrt(np.diff(ff.kn))[:, None]
        pad = lambda M: np.pad(M, (0, ff.K - ff.Kt))  # the tail is not smoothed
        self.PE, self.Pk = pad(np.kron(dE.T @ dE, J) / nk), pad(np.kron(I, dk.T @ dk))

    def lnl(self, x, sel=None, frac=1.0):
        """(lnL, gradient) over the stars sel = {set: mask}; frac = fraction of stars used (thins the Poisson term)"""
        K = self.ff.K
        w = np.exp(x[:K])
        nf = np.exp(x[K])
        g = np.zeros_like(x)
        tot = 0.0
        p = K + 1
        for key, d in self.D.items():
            m = slice(None) if sel is None else sel[key]
            A = d["A"][m]
            b = d["b"][m]
            a = A @ w
            # Gaia: Poisson likelihood of positions and velocities together
            if "G" in d:
                L = a + nf * b + 1e-300
                tot += np.sum(np.log(L * frac)) - frac * (d["G"] @ w + nf * d["H"])
                g[:K] += w * ((1 / L) @ A - frac * d["G"])
                g[K] += nf * (np.sum(b / L) - frac * d["H"])
            else:
                # HST and LOS: velocities given the position, with a cluster fraction e in each cell
                S = d["S"][m]
                c = d["cell"][m]
                s = S @ w + 1e-300
                et = 1 / (1 + np.exp(-x[p : p + d["nc"]]))
                e = et[c]
                fo = d["fo"]
                pc = (1 - fo) * a / s + (fo * d["po"][m] if fo else 0.0)
                L = e * pc + (1 - e) * b + 1e-300
                tot += np.sum(np.log(L))
                q = e * (1 - fo) / L / s
                g[:K] += w * (q @ A - (q * a / s) @ S)
                g[p : p + d["nc"]] += np.bincount(c, (pc - b) / L * e * (1 - e), minlength=d["nc"])
                p += d["nc"]
        return tot, g

    def penalty(self, x, lamE, lamk):
        """(penalty, gradient): smoothness along E (lamE) and circularity (lamk), inner density, and weak prior on the fractions."""
        K = self.ff.K
        lw = x[:K]
        w = np.exp(lw)
        g = np.zeros_like(x)
        pe, pk = self.PE @ lw, self.Pk @ lw
        val = 0.5 * lamE * lw @ pe + 0.5 * lamk * lw @ pk
        g[:K] = lamE * pe + lamk * pk
        si, sr = self.Qi @ w, self.Qr @ w
        t = (np.log(si) - np.mean(np.log(sr))) / self.sig_in**2
        val += 0.5 * np.sum(t**2) * self.sig_in**2
        g[:K] += w * (t @ (self.Qi / si[:, None]) - t.sum() * np.mean(self.Qr / sr[:, None], 0))
        et = x[K + 1 :]  # weak prior keeps the fractions off the edges
        return val + 0.5 * np.sum((et - 4) ** 2) / 9, g + np.r_[np.zeros(K + 1), (et - 4) / 9]

    def start(self):
        """Starting point: all tiles equal, with the best normalisation and field density for the Gaia stars."""
        d = self.D["gaia"]
        K = self.ff.K
        _, N, nf, _ = LK._profile_counts(d["A"].sum(1), d["b"], d["G"].sum(), d["H"])
        return np.r_[np.full(K, np.log(N)), np.log(nf), np.full(sum(self.nc), 4.0)]

    def fit(self, lamE, lamk, sel=None, frac=1.0, x0=None, maxiter=600, mid=None):
        """mid: centre of the bounds on ln w (default: the starting value), so that the bounds need not move with the start"""
        x0 = self.start() if x0 is None else x0
        mid = x0[0] if mid is None else mid

        def fun(x):
            a, ga = self.lnl(x, sel, frac)
            b, gb = self.penalty(x, lamE, lamk)
            return b - a, gb - ga

        bd = [(mid - 12, mid + 12)] * self.ff.K + [(None, None)] + [(-12, 14)] * sum(self.nc)
        r = minimize(
            fun,
            x0,
            jac=True,
            method="L-BFGS-B",
            bounds=bd,
            options=dict(maxiter=maxiter, maxfun=3 * maxiter, ftol=1e-11, gtol=1e-3, maxcor=30),
        )
        return dict(
            x=r.x,
            w=np.exp(r.x[: self.ff.K]),
            lnL=self.lnl(r.x)[0],
            obj=-float(r.fun),
            nit=r.nit,
            ok=bool(r.success),
        )

    def fit_ref(self, sel=None, frac=1.0):
        """reference shape (all tiles equal): only the number of stars, the field and the cell fractions are free"""
        K = self.ff.K
        x0 = self.start()

        def fun(v):
            x = np.r_[np.full(K, v[0]), v[1:]]
            a, ga = self.lnl(x, sel, frac)
            b, gb = self.penalty(x, 0.0, 0.0)
            g = gb - ga
            return b - a, np.r_[g[:K].sum(), g[K:]]

        q = minimize(
            fun, x0[K - 1 :], jac=True, method="L-BFGS-B", options=dict(maxiter=300, ftol=1e-13, gtol=1e-3)
        )
        x = np.r_[np.full(K, q.x[0]), q.x[1:]]
        return dict(
            x=x, w=np.exp(x[:K]), lnL=self.lnl(x)[0], obj=-float(q.fun), nit=q.nit, ok=bool(q.success)
        )

    def folds(self, nfold=5, seed=0):
        """Random cross-validation fold (0 ... nfold - 1) of every star, for each data set."""
        rng = np.random.default_rng(seed)
        return {k: rng.integers(0, nfold, len(d["b"])) for k, d in self.D.items()}

    def cv(self, lams, nfold=5, seed=0):
        """held-out lnL (sum over folds) of each (lamE, lamk), and of the reference f0"""
        F = self.folds(nfold, seed)
        out = []
        for lam in list(lams) + [None]:
            t = np.zeros(nfold)
            for i in range(nfold):
                tr = {k: v != i for k, v in F.items()}
                f = self.fit_ref(tr, 1 - 1 / nfold) if lam is None else self.fit(*lam, tr, 1 - 1 / nfold)
                t[i] = self.lnl(f["x"], {k: v == i for k, v in F.items()}, 1 / nfold)[0]
            out.append(t)
        return np.array(out)
