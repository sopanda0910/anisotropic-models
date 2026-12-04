"""Recovering the energy part f1(E) of a DF from a density (Mode I; THEORY §5, §7.4).  G = 1.

eddington(rho, pot, E_max)
    Isotropic Eddington inversion, written with psi = E_max - Phi, eps = E_max - E:
        f(eps) = 1/(sqrt(8) pi^2) d/d(eps) int_0^eps (d rho/d psi) d psi / sqrt(eps - psi).

volterra(rho, pot, h, E_max, ...)
    General inversion for f(E, L) = f1(E) h(E, L) with any anisotropy factor h. The density
        rho(r) = int_{Phi(r)}^{E_max} dE f1(E) K(E, r),
        K(E, r) = 4 pi sqrt(2(E-Phi)) int_0^{pi/2} d eta sin(eta) h(E, r sqrt(2(E-Phi)) sin eta)
    is a Volterra equation of the first kind. Following Binney's eq (3.62) we factor out the
    asymptotic behaviour f1 = (E_max - E)^nu * g(E), represent g as piecewise constant on an
    energy grid running inward from E_max, collocate at the radii where Phi(r_j) = E_j, and
    solve the lower-triangular system by forward substitution ("marching").
"""
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from .quad import eta_rule


def _gl01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w


# ---------------------------------------------------------------- isotropic Eddington
def eddington(rho, pot, E_max=0.0, n=600, nt=200):
    """Return a callable f(E) (zero for E >= E_max) for density rho(r) in potential pot."""
    r = pot.r
    psi = E_max - pot.phi_grid
    good = psi > 0
    r, psi = r[good], psi[good]
    # d rho / d psi = (d rho/dr) / (d psi/dr), with d psi/dr = -M/r^2
    lr = np.log(r)
    lrho = np.log(rho(r))
    dlrho = CubicSpline(lr, lrho).derivative()(lr)
    drho_dpsi = (rho(r) * dlrho / r) / (-pot.mass(r) / r**2)
    # interpolate d rho/d psi as a function of psi (psi decreases with r -> reverse)
    order = np.argsort(psi)
    dfun = PchipInterpolator(psi[order], drho_dpsi[order], extrapolate=True)
    # energy nodes = psi at (a subsample of) the log-spaced radial grid: this resolves both
    # the outskirts (eps -> 0) and the centre (eps -> psi(0)), where f may diverge (cusps).
    eps = np.unique(psi[:: max(1, psi.size // n)])
    t, wt = _gl01(nt)
    # G(eps) = int_0^1 2 sqrt(eps) rho'(eps (1 - t^2)) dt
    Gv = np.array([2 * np.sqrt(e) * np.sum(wt * dfun(e * (1 - t * t))) for e in eps])
    # local (2nd-order) derivative: a global cubic spline rings when G blows up at the
    # cusp end (G ~ (1-eps)^-3/2 for Hernquist) and contaminates f everywhere.
    fe = np.gradient(Gv, np.log(eps)) / eps / (np.sqrt(8) * np.pi**2)
    fint = PchipInterpolator(eps, fe, extrapolate=False)

    def f(E):
        e = E_max - np.asarray(E, float)
        out = np.nan_to_num(fint(e), nan=0.0)
        return np.where(e > 0, out, 0.0)
    f.eps, f.values = eps, fe
    return f


# ---------------------------------------------------------------- general Volterra
def kernel(E, r, phi_r, h, neta=48):
    """K(E, r) for arrays E (energies > phi_r) at a single radius r."""
    E = np.atleast_1d(E)
    eta, deta = eta_rule(6, 7)
    v = np.sqrt(np.maximum(2 * (E - phi_r), 0.0))
    L = r * v[:, None] * np.sin(eta)[None, :]
    hv = h(np.broadcast_to(E[:, None], L.shape), L)
    return 4 * np.pi * v * np.sum(hv * np.sin(eta)[None, :] * deta[None, :], axis=1)


def volterra(rho, pot, h, E_max=0.0, N=160, nsub=6, end_frac=1e-6, lam=1e-8,
             f_ref=None, oversample=2, col_margin=3.0):
    """Solve rho(r) = int_{Phi(r)}^{E_max} f1(E) K(E, r) dE for f1 (THEORY §7.4).

    Method. (It replaces Binney's marching scheme (3.62). We found that scheme unstable when
    the kernel vanishes on the diagonal, i.e. for beta <= 0. See PLAN.md log.)
      * eps = E_max - E, eps_max = E_max - Phi(centre). Energy coordinate
        s = ln[eps / (eps_max - eps)] (logit), which resolves both the outskirts (eps -> 0)
        and the centre (eps -> eps_max, important for cusps).
      * f1(eps) = f_ref(eps) * g(s), where f_ref is the isotropic Eddington DF of the same
        density (so g = 1 exactly when h = 1). g is a sum of N piecewise-linear hat functions,
        uniform in s on [logit(end_frac), logit(1 - end_frac)].
      * Collocate at oversample*N radii, keeping col_margin (in s) away from both grid
        ends. At the outer end, energies below the grid are missing from the integral. At
        the inner end, the radial grid runs out.
      * Relative-weighted least squares + Tikhonov penalty lam*|second difference of g|^2,
        which only matters for the few nearly unconstrained nodes at the grid ends.
    Returns callable f1(E); attributes eps, g, values (f1 at nodes), residual (relative).
    """
    if f_ref is None:
        f_ref = eddington(rho, pot, E_max)
    eps_max = E_max - float(pot.phi(pot.r[0]))
    to_eps = lambda s: eps_max / (1.0 + np.exp(-s))
    s_lo, s_hi = np.log(end_frac / (1 - end_frac)), np.log((1 - end_frac) / end_frac)
    s_nodes = np.linspace(s_lo, s_hi, N)
    ds = s_nodes[1] - s_nodes[0]
    s_col = np.linspace(s_lo + col_margin, s_hi - col_margin, oversample * N)
    eps_col = to_eps(s_col)
    r_col = pot.r_of_phi(E_max - eps_col)
    x, w = _gl01(nsub)
    A = np.zeros((s_col.size, N))
    for j, (sj, rj) in enumerate(zip(s_col, r_col)):
        phi_j = E_max - eps_col[j]
        edges = np.append(s_nodes[s_nodes < sj], sj)
        sa, sb = edges[:-1], edges[1:]
        ss = sa[:, None] + (sb - sa)[:, None] * x[None, :]
        ww = (sb - sa)[:, None] * w[None, :]
        # last interval: K ~ sqrt(eps_j - eps) -> cluster nodes at the top (t^2 map)
        ss[-1] = sb[-1] - (sb[-1] - sa[-1]) * x * x
        ww[-1] = 2 * (sb[-1] - sa[-1]) * x * w
        ss, ww = ss.ravel(), ww.ravel()
        ee = to_eps(ss)
        jac = ee * (1 - ee / eps_max)                       # d eps / d s
        integrand = ww * jac * f_ref(E_max - ee) * kernel(E_max - ee, rj, phi_j, h)
        pos = (ss - s_lo) / ds
        k0 = np.clip(np.floor(pos).astype(int), 0, N - 2)
        a1 = pos - k0
        row = np.zeros(N)
        np.add.at(row, k0, integrand * (1 - a1))
        np.add.at(row, k0 + 1, integrand * a1)
        A[j] = row
    b = rho(r_col)
    Aw, bw = A / b[:, None], np.ones_like(b)
    if lam > 0:
        D = np.diff(np.eye(N), 2, axis=0)
        Aw = np.vstack([Aw, np.sqrt(lam) * D])
        bw = np.concatenate([bw, np.zeros(N - 2)])
    g, *_ = np.linalg.lstsq(Aw, bw, rcond=None)
    resid = A @ g / b - 1
    eps_nodes = to_eps(s_nodes)
    gint = PchipInterpolator(s_nodes, g, extrapolate=True)

    def f1(E):
        e = np.clip(E_max - np.asarray(E, float), eps_nodes[0], eps_nodes[-1])
        val = f_ref(E_max - e) * gint(np.log(e / (eps_max - e)))
        return np.where(E_max - np.asarray(E, float) > 0, val, 0.0)
    f1.eps, f1.g, f1.values, f1.residual = eps_nodes, g, f_ref(E_max - eps_nodes) * g, resid
    f1.r_col = r_col
    return f1


# ---------------------------------------------------------------- Osipkov-Merritt
def eddington_om(rho, pot, ra, E_max=0.0, **kw):
    """Osipkov-Merritt inversion (Binney p. 135): Eddington's formula with E -> Q and
    rho -> (1 + r^2/ra^2) rho. Returns f1(Q); use with gcdf.df.DF_OM(f1, ra)."""
    rho_q = lambda r: (1 + (np.asarray(r) / ra) ** 2) * rho(r)
    return eddington(rho_q, pot, E_max, **kw)
