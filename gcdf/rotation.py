"""Rotating extension f(E, L, L_z) = f_even(E, L) [1 + kappa R(x)]   (THEORY §10).

R is odd with |R| <= 1, so for |kappa| <= 1 the DF stays positive. The odd part integrates to
zero in every even moment, so the density, the potential, every inversion and all second
moments <v_i v_j> are those of f_even. Only the mean streaming changes.

Two choices of the argument x (`mode`):
  "Lz"         x = L_z / L0   (default). Rotation switches off for L_z << L0, so the mean
               rotation rises smoothly (linearly) from the centre. Recommended.
  "direction"  x = L_z / L.   Depends only on the orientation of the orbital plane. This
               gives a finite mean rotation arbitrarily close to the centre, i.e. a
               discontinuous rotation field at r = 0 (unphysical for cored clusters).
               Kept for comparison.

Mean streaming. At (r, theta), theta measured from the rotation axis, use velocity
coordinates v_r = v cos(eta), v_theta = v sin(eta) cos(psi), v_phi = v sin(eta) sin(psi).
Then L_z = r sin(theta) v sin(eta) sin(psi), and

  rho <v_phi>(r, theta) = kappa * 2 int_0^vmax v^3 dv int_0^{pi/2} sin^2(eta) f_even(E, r v sin eta) G(a) d eta,
  G(a) = int_0^{2pi} sin(psi) R(a sin psi) d psi,
  a = r sin(theta) v sin(eta) / L0      ("Lz" mode)    or   a = sin(theta)   ("direction").

In "direction" mode this separates into Q(sin theta) T(r) (THEORY T.20a).
Dispersions about the mean: sigma_phi^2 = <v_phi^2>(even) - <v_phi>^2.

General rotating DFs (`GeneralRotatingDF`): any f(E, L, L_z) whose orientation average
f_even(E, L) = (1/2) int_{-1}^{1} f(E, L, L mu) d mu is used for the (spherical) density and
all even moments, while the streaming uses the full f:
  rho <v_phi> = 2 int v^3 dv int sin^2(eta) H(E, L, sin theta) d eta,
  H(E, L, s) = int_0^{2pi} sin(psi) f(E, L, L s sin psi) d psi      (numerical, n_psi points).
The family implemented is the rigid rotator (`rigid_rotator_king`, THEORY §10.3, T.25):
f = f_King(eps + omega L_z), i.e. a lowered isothermal in a frame rotating at omega
(Wilson 1975; Varri & Bertin 2012), truncated at eps = 0. Its true density is flattened by
O(omega^2); we keep only the spherical average (spherical approximation).
"""
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from .quad import eta_rule, v_rule

_GL = {}


def _gl01(n):
    """Cached Gauss-Legendre nodes and weights on [0, 1]."""
    if n not in _GL:
        x, w = np.polynomial.legendre.leggauss(n)
        _GL[n] = (0.5 * (x + 1), 0.5 * w)
    return _GL[n]


def R_tanh(delta):
    """R(x) = tanh(x/delta)/tanh(1/delta) for "direction" mode (R(+-1) = +-1);
    delta = inf gives R(x) = x."""
    if np.isinf(delta):
        return lambda x: x
    return lambda x: np.tanh(x / delta) / np.tanh(1 / delta)


class RotatingDF:
    """f(E, L, Lz) = f_even(E, L) [1 + kappa R(x)], x = Lz/L0 ("Lz") or Lz/L ("direction").
    Default R = tanh."""

    def __init__(self, f_even, kappa, R=None, mode="Lz", L0=1.0):
        if abs(kappa) > 1:
            raise ValueError("|kappa| <= 1 required for positivity")
        self.f_even, self.kappa, self.mode, self.L0 = f_even, kappa, mode, L0
        self.R = R if R is not None else np.tanh
        self.E_max = f_even.E_max
        a = np.concatenate([[0.0], np.geomspace(1e-4, 1e4, 400)])
        self._a_grid = a
        self._G_grid = self._G_direct(a)

    def x(self, L, Lz):
        """Argument of the rotation function R: L_z/L0 in "Lz" mode, L_z/L in "direction" mode."""
        if self.mode == "Lz":
            return Lz / self.L0
        return np.where(L > 0, Lz / np.maximum(L, 1e-300), 0.0)

    def __call__(self, E, L, Lz):
        return self.f_even(E, L) * (1 + self.kappa * self.R(self.x(L, Lz)))

    def _G_direct(self, a, n=512):
        """G(a) = int_0^{2 pi} sin(psi) R(a sin psi) dpsi with n points; gives the mean streaming."""
        psi = (np.arange(n) + 0.5) * 2 * np.pi / n
        a = np.atleast_1d(a)
        return np.sum(np.sin(psi)[None, :] * self.R(a[:, None] * np.sin(psi)[None, :]), 1) * 2 * np.pi / n

    def G(self, a):
        """G(a) interpolated in a table (G is odd in a)."""
        a = np.asarray(a, float)
        sgn = np.sign(a)
        return sgn * np.interp(np.abs(a), self._a_grid, self._G_grid)

    def Q(self, s):
        """'direction' mode angular factor Q(s) = G(s)."""
        return self.G(s)


def _king_unscaled(eps):
    return np.expm1(np.clip(eps, 0.0, None))


def h_rigid_rotator_king(omega, E_max=0.0):
    """Even (orientation-averaged) part of f = A[exp(eps + omega Lz) - 1]_+ Theta(eps),
    divided by the King f1 = A(e^eps - 1), as an anisotropy factor h(E, L) for solve_mode2.
    Closed form with a = omega L, mu_m = max(-1, -eps/a) (counter-rotating stars with
    eps + omega Lz < 0 are absent):
        f_even/A = (1/2) [ e^eps (e^a - e^(a mu_m)) / a - (1 - mu_m) ].
    h -> 1 as L -> 0 (central isotropy) and grows with L (tangential bias)."""
    def h(E, L):
        eps = np.maximum(E_max - np.asarray(E, float), 1e-300)
        a = np.maximum(omega * np.asarray(L, float), 1e-12)
        mu_m = np.maximum(-1.0, -eps / a)
        # e^eps (e^a - e^(a mu_m))/a = e^(eps + a mu_m) * expm1(a (1 - mu_m)) / a
        term = np.exp(eps + a * mu_m) * np.expm1(a * (1 - mu_m)) / a
        avg = 0.5 * (term - (1 - mu_m))
        out = avg / np.maximum(_king_unscaled(eps), 1e-300)
        return np.where(omega * np.asarray(L, float) < 1e-10, 1.0, out)
    return h


class GeneralRotatingDF:
    """Rotating model from a full DF f(E, L, Lz) (callable `f_full`) and its spherical,
    orientation-averaged part `f_even` (a gcdf.df.DF, e.g. a solved Mode II model's df).
    Used by rho_vphi / streaming_table like RotatingDF (kappa is fixed at 1)."""

    kappa = 1.0

    def __init__(self, f_full, f_even, n_psi=48):
        self.f_full, self.f_even, self.E_max = f_full, f_even, f_even.E_max
        self.n_psi = n_psi
        self._psi = (np.arange(n_psi) + 0.5) * 2 * np.pi / n_psi

    def __call__(self, E, L, Lz):
        return self.f_full(E, L, Lz)

    def H(self, E, L, s):
        """H(E, L, s) = int_0^{2pi} sin(psi) f(E, L, L s sin psi) d psi on arrays E, L."""
        sp = np.sin(self._psi)
        E3 = np.asarray(E, float)[..., None]
        L3 = np.asarray(L, float)[..., None]
        f = self.f_full(np.broadcast_to(E3, E3.shape[:-1] + sp.shape), np.broadcast_to(L3, L3.shape[:-1] + sp.shape),
                        L3 * s * sp)
        return np.sum(sp * f, -1) * 2 * np.pi / self.n_psi


def rigid_rotator_king(model, omega):
    """GeneralRotatingDF for a Mode II model solved with h = h_rigid_rotator_king(omega)
    (King energy part, any normalisation): f = f1(E - omega Lz) for E < E_max."""
    f1 = model.df.f1
    E_max = model.df.E_max

    def f_full(E, L, Lz):
        E = np.asarray(E, float)
        return np.where(E < E_max, f1(np.minimum(E - omega * np.asarray(Lz, float), E_max)), 0.0)
    rdf = GeneralRotatingDF(f_full, model.df)
    rdf.omega = omega
    return rdf


def u_differential(omega, L1):
    """Rotating-frame shift u(Lz) = omega Lz / (1 + (Lz/L1)^2) (Varri & Bertin 2012, c = 1).
    Rigid (u = omega Lz) for |Lz| << L1; peaks at |Lz| = L1 (u = omega L1/2); -> 0 beyond,
    so loosely bound outer stars do not rotate. L1 = inf recovers the rigid rotator."""
    if np.isinf(L1):
        return lambda Lz: omega * np.asarray(Lz, float)
    return lambda Lz: omega * np.asarray(Lz, float) / (1 + (np.asarray(Lz, float) / L1) ** 2)


def h_orientation_average(u, eps_max, n_mu=64, n_eps=160, n_L=160, L_range=(1e-4, 1e4)):
    """Anisotropy factor h(E, L) = f_even/f_King for f = f_King(eps + u(Lz)) Theta(eps), with
    f_even the orientation average over Lz = L mu, mu uniform on [-1, 1] (THEORY T.26 for a
    general u). Tabulated on (ln eps, ln L) and interpolated (bilinear), because the
    average is needed inside the Poisson integration. E_max = 0."""
    from scipy.interpolate import RegularGridInterpolator
    mu, wmu = np.polynomial.legendre.leggauss(n_mu)
    le = np.linspace(np.log(1e-5), np.log(eps_max * 1.05), n_eps)
    lL = np.linspace(np.log(L_range[0]), np.log(L_range[1]), n_L)
    eps = np.exp(le)[:, None, None]
    L = np.exp(lL)[None, :, None]
    x = eps + u(L * mu[None, None, :])
    avg = 0.5 * np.sum(wmu * np.expm1(np.clip(x, 0, None)), -1)
    table = avg / np.expm1(np.exp(le))[:, None]
    interp = RegularGridInterpolator((le, lL), np.log(np.maximum(table, 1e-300)), bounds_error=False, fill_value=None)

    def h(E, L):
        e = np.clip(np.log(np.maximum(-np.asarray(E, float), 1e-300)), le[0], le[-1])
        l = np.log(np.maximum(np.asarray(L, float), L_range[0]))
        l = np.minimum(l, lL[-1])
        e, l = np.broadcast_arrays(e, l)
        return np.exp(interp(np.stack([e, l], -1)))
    h.table = (le, lL, table)
    return h


def differential_rotator_king(model, u, h_extra=None):
    """GeneralRotatingDF for f = f1(E - u(Lz)) [* h_extra(E, L)], E < E_max, for a Mode II
    model solved with h = h_orientation_average(u, W0) [* h_extra]."""
    f1, E_max = model.df.f1, model.df.E_max

    def f_full(E, L, Lz):
        E = np.asarray(E, float)
        f = np.where(E < E_max, f1(np.minimum(E - u(Lz), E_max)), 0.0)
        return f if h_extra is None else f * h_extra(E, L)
    return GeneralRotatingDF(f_full, model.df)


def rho_vphi(rdf, pot, r, sin_theta, nv=96):
    """rho <v_phi> at matching arrays (r, sin_theta)."""
    r = np.atleast_1d(np.asarray(r, float))
    st = np.broadcast_to(np.atleast_1d(sin_theta), r.shape)
    eta, deta = eta_rule()
    out = np.zeros_like(r)
    fe = rdf.f_even
    for i, (ri, si) in enumerate(zip(r, st)):
        phi = float(pot.phi(ri))
        vmax = np.sqrt(max(2 * (fe.E_max - phi), 0.0))
        if vmax == 0:
            continue
        v, dv = v_rule(vmax, nv, fe.E_max - phi, getattr(fe, "eps_break", None))
        E = 0.5 * v * v + phi
        L = ri * v[:, None] * np.sin(eta)[None, :]
        Eb = np.broadcast_to(E[:, None], L.shape)
        if hasattr(rdf, "H"):
            integrand = rdf.H(Eb, L, si)
        else:
            f = fe(Eb, L)
            a = (si * L / rdf.L0) if rdf.mode == "Lz" else np.full(L.shape, si)
            integrand = f * rdf.G(a)
        out[i] = 2 * np.sum((v**3 * dv)[:, None] * (np.sin(eta) ** 2 * deta)[None, :] * integrand)
    return rdf.kappa * out


def mean_vphi(rdf, pot, r, theta, rho=None):
    """Intrinsic mean rotation <v_phi>(r, theta) on matching arrays r, theta."""
    from .moments import moments
    r = np.atleast_1d(r)
    if rho is None:
        rho = moments(rdf.f_even, pot, r)["rho"]
    return rho_vphi(rdf, pot, r, np.sin(theta)) / rho


def streaming_table(rdf, pot, r_grid, n_s=21):
    """Tabulate rho<v_phi> on (ln r, sin theta) for projection."""
    s = np.linspace(0, 1, n_s)
    RR, SS = np.meshgrid(r_grid, s, indexing="ij")
    F = rho_vphi(rdf, pot, RR.ravel(), SS.ravel()).reshape(RR.shape)
    return RegularGridInterpolator((np.log(r_grid), s), F, bounds_error=False, fill_value=0.0)


def project_rotation(table, r_grid, rho_grid, x, y, incl, nz=400):
    """Density-weighted line-of-sight means of the streaming velocity at sky points (x, y).

    table: from streaming_table (rho <v_phi> on (ln r, sin theta)).
    Frame: x, y on the sky, z along the line of sight pointing AWAY from the observer
    (v_z > 0 is receding, i.e. v_los). The rotation axis lies in the y-z plane at angle
    `incl` from the line of sight (incl = 90 deg: edge-on, axis along +y).
    Returns (Sigma, <v_x>, <v_y>, <v_los>).
    """
    from scipy.interpolate import PchipInterpolator
    lr = np.log(r_grid)
    good = rho_grid > 0
    lrho = PchipInterpolator(lr[good], np.log(rho_grid[good]), extrapolate=False)
    n = np.array([0.0, np.sin(incl), np.cos(incl)])
    x = np.atleast_1d(x); y = np.atleast_1d(y)
    out = np.zeros((4, x.size))
    zmax = r_grid[-1]
    for k, (xi, yi) in enumerate(zip(x, y)):
        Rk = np.hypot(xi, yi)
        zp = np.geomspace(max(Rk, r_grid[0]) * 1e-4, zmax, nz)
        z = np.concatenate([-zp[::-1], [0.0], zp])
        p = np.stack([np.full_like(z, xi), np.full_like(z, yi), z], -1)
        r = np.linalg.norm(p, axis=1)
        inside = (r > r_grid[0]) & (r < r_grid[-1])
        lrc = np.log(np.clip(r, r_grid[0], r_grid[-1]))
        rho = np.where(inside, np.nan_to_num(np.exp(lrho(lrc)), nan=0.0), 0.0)
        c = np.cross(np.broadcast_to(n, p.shape), p)
        Rc = np.linalg.norm(c, axis=1)
        e_phi = c / np.maximum(Rc, 1e-300)[:, None]
        sin_th = np.clip(Rc / np.maximum(r, 1e-300), 0, 1)
        flux = np.where(inside, table(np.stack([lrc, sin_th], -1)), 0.0)
        Sigma = np.trapezoid(rho, z)
        out[0, k] = Sigma
        for j in range(3):
            out[1 + j, k] = np.trapezoid(flux * e_phi[:, j], z) / Sigma
    return out[0], out[1], out[2], out[3]
