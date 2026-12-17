"""Mode I models with a FIXED stellar density: anisotropy, dark matter and a central black hole
(THEORY §17).  G = 1, model units of the Mode II fit the density comes from.

This is the scheme of the project brief: hold the stellar density rho_*(r) fixed (it is what
the star counts measure), put it in a potential that may also contain dark matter and a black
hole, choose the anisotropy, and recover the energy part of the DF by inversion. Every model
in a scan therefore has the same rho_*(r) outside the black hole's sphere of influence, and
the data can only discriminate through the kinematics.

    Phi_cl  = Phi[rho_* + rho_DM]                 cluster (+ halo) potential
    Phi_tot = Phi_cl - M_bh / r                   with the black hole
    E_max   = Phi(r_t)                            f = 0 for E >= E_max (r_t = edge of rho_*)

Cluster stars: f_cl(E, L) = g(E) [1 + k]^(-alpha),  k = L^2 / (2 r_a^2 (E_max - E))
(Cuddeford-Louis, Binney eq. 3.53-3.54); g is found by inverting rho_* in Phi_cl
(gcdf.inversion.volterra, Binney eq. 3.61). g < 0 anywhere means that (r_a, alpha, halo) is
not a physical model for this density.

Black hole (Binney §3.1.7 "nesting ergodic components" and §8.2): with the BH present the
cluster's DF is evaluated not at a star's energy E but at E2, the energy of the circular orbit
in Phi_cl that has the same angular momentum L_c(E) as the circular orbit of energy E in
Phi_tot. Far from the BH, E2 = E - (tiny) and nothing changes; deep in its well L_c -> 0, so
E2 -> Phi_cl(0) and the cluster DF saturates at its central value (core stars are drawn in,
not given infinite phase-space density). A Bahcall-Wolf cusp is added as a second component,
evaluated likewise at E1, the circular energy with the same L_c in the BH's Kepler potential,
and tapered as in Binney eq. (3.31):

    f_BW = A |E1|^(1/4) exp[-L_c^2 / (M_bh r_cut)],   E1 = -M_bh^2 / (2 L_c^2).

A is set by Binney eq. (8.40) with rho_0 = rho_*(0) at r_0 = r_infl (the cusp density joins
the core density at the radius of influence), r_cut = r_cut_fac * r_infl, both adjustable.
The anisotropy factor is applied to the cluster component only, with the same k (the cusp is
isotropic: relaxation inside r_infl is fast).

The potential is NOT iterated to include the extra mass that the BH draws in (the cusp mass
is reported as `m_cusp`; it is small for the BH masses of interest). This is the book's "we
assume the potential is known" simplification.
"""
import numpy as np
from scipy.interpolate import PchipInterpolator, CubicSpline

from .potential import SphericalPotential
from .inversion import volterra, eddington
from .df import h_cuddeford_louis, h_isotropic
from . import moments as _mom
from . import project as _proj


def _circ_tables(pot, rmin, rmax, n=3000):
    """ln L_c -> E_c for circular orbits in pot (monotonic), and E -> L_c."""
    r = np.geomspace(rmin, rmax, n)
    L = np.sqrt(pot.mass(r) * r)
    E = pot.phi(r) + pot.mass(r) / (2 * r)
    return r, L, E


class NestedDF:
    """f(E, L) = f_cl(E2) h(E2, L) + f_BW(E1) [taper]; see module docstring.

    Without a black hole this is just f_cl(E) h(E, L)."""

    def __init__(self, g, h, E_max, pot_cl=None, pot_tot=None, M_bh=0.0, A_bw=0.0, r_cut=np.inf,
                 rgrid=(1e-7, 1e4)):
        self.g, self.h, self.E_max = g, h, E_max
        self.M_bh, self.A_bw, self.r_cut = M_bh, A_bw, r_cut
        self.eps_break = None
        if M_bh > 0:
            r, Lt, Et = _circ_tables(pot_tot, *rgrid)
            _, Lc, Ec = _circ_tables(pot_cl, *rgrid)
            # E (total) -> ln L_c ; ln L -> E2 in the cluster potential
            self._lL_of_E = PchipInterpolator(Et, np.log(Lt), extrapolate=True)
            self._E2_of_lL = PchipInterpolator(np.log(Lc), Ec, extrapolate=True)
            self._Ecl_min = float(Ec[0])

    def maps(self, E):
        """Return (E2, L_c, E1) for total energies E."""
        E = np.asarray(E, float)
        lL = self._lL_of_E(E)
        Lc = np.exp(lL)
        E2 = np.maximum(self._E2_of_lL(np.maximum(lL, self._E2_of_lL.x[0])), self._Ecl_min)
        E1 = -0.5 * (self.M_bh / Lc) ** 2
        return E2, Lc, E1

    def __call__(self, E, L):
        """f(E, L): cluster part g h evaluated in the cluster-only potential, plus the Bahcall-Wolf cusp if there is a black hole."""
        E = np.asarray(E, float)
        Eb, Lb = np.broadcast_arrays(E, np.asarray(L, float))
        out = np.zeros(Eb.shape)
        ok = Eb < self.E_max
        if not np.any(ok):
            return out
        e, l = Eb[ok], Lb[ok]
        if self.M_bh > 0:
            E2, Lc, E1 = self.maps(e)
            # g and h are defined in Phi_cl (zero for E2 >= its edge energy)
            val = self.g(E2) * self.h(E2, l)
            val += self.A_bw * np.abs(E1) ** 0.25 * np.exp(-Lc * Lc / (self.M_bh * self.r_cut))
        else:
            val = self.g(e) * self.h(e, l)
        out[ok] = val
        return out

    def f1(self, E):   # for code that wants an energy part (moments' kink handling)
        return self(E, np.zeros_like(np.asarray(E, float)))


class Mode1Model:
    """Container with the interface gcdf.vdf.vdf_table and fit_star expect (.pot, .df, .r_t,
    .r, .project). Build with `build_mode1`."""

    def moments(self, r, **kw):
        return _mom.moments(self.df, self.pot, r, **kw)

    def project(self, R, nr=300):
        """Projected density and velocity dispersions at projected radii R (model units); nr radii in the line-of-sight integral."""
        rg = np.geomspace(max(self.r[1], 1e-4 * self.r_t), self.r_t * 0.999, nr)
        m = self.moments(rg)
        return _proj.project(rg, m["rho"], m["rho_sr2"], m["beta"], R)

    def __repr__(self):
        return (f"Mode1Model(ra={self.ra:g}, alpha={self.alpha}, M_bh={self.M_bh:.3g}, "
                f"M_dm(<rt)={self.M_dm_rt:.3g}, M*={self.M_star:.4g}, g_min/g_max={self.g_neg:.2e})")


def eddington_psi(rho, pot, E_max, r_t, n=1200, nt=400, psi_min_frac=1e-5, psi_min=None):
    """Isotropic Eddington inversion for a TRUNCATED density, done in psi = E_max - Phi.

    gcdf.inversion.eddington differentiates ln rho against ln r, which is ill-conditioned at
    the tidal radius (ln rho -> -inf); the f it returns has negative wiggles at small binding
    energy and the outer density comes back wrong by factors of several. Here rho(psi) is
    tabulated on nodes log-spaced in psi down to psi_min_frac * psi(0); near the edge
    rho ~ psi^n (n = 5/2 for King), so ln rho is a smooth function of ln psi. Then
        G(eps) = int_0^eps rho'(psi) dpsi / sqrt(eps - psi) = 2 sqrt(eps) int_0^1 rho'(eps(1-t^2)) dt
        f(eps) = G'(eps) / (sqrt(8) pi^2),
    with G' from a spline of ln G against ln eps (G ~ eps^(n-1/2) at the edge)."""
    psi0 = E_max - float(pot.phi(pot.r[0]))
    if psi_min is None:
        psi_min = psi_min_frac * psi0
    lpsi = np.linspace(np.log(psi_min), np.log(psi0 * (1 - 1e-12)), n)
    psi = np.exp(lpsi)
    r = pot.r_of_phi(E_max - psi)
    rr = np.minimum(r, r_t * (1 - 1e-12))
    lrho = np.log(np.maximum(rho(rr), 1e-300))
    sp = CubicSpline(lpsi, lrho)
    dsp = sp.derivative()
    # power-law index at the edge, fitted over the first decade in psi (spline end derivatives
    # are noisy, and below ~1e-5 psi0 the potential grid cannot resolve psi(r) near r_t anyway)
    k = int(np.searchsorted(lpsi, lpsi[0] + np.log(10.0)))
    s_edge = float((lrho[k] - lrho[0]) / (lpsi[k] - lpsi[0]))

    def drho(p):
        p = np.asarray(p, float)
        lp = np.log(np.maximum(p, 1e-300))
        inside = lp >= lpsi[0]
        lpc = np.clip(lp, lpsi[0], lpsi[-1])
        val = np.exp(sp(lpc)) / np.exp(lpc) * dsp(lpc)
        # below the first node: rho = rho_0 (psi/psi_0)^s_edge
        ext = np.exp(sp(lpsi[0]) + s_edge * (lp - lpsi[0])) / np.maximum(p, 1e-300) * s_edge
        return np.where(inside, val, np.where(p > 0, ext, 0.0))
    x, w = np.polynomial.legendre.leggauss(nt)
    t, wt = 0.5 * (x + 1), 0.5 * w
    eps = psi[::2]
    G = np.array([2 * np.sqrt(e) * np.sum(wt * drho(e * (1 - t * t))) for e in eps])
    G = np.maximum(G, 1e-300)
    lG = CubicSpline(np.log(eps), np.log(G))
    fe = G / eps * lG.derivative()(np.log(eps)) / (np.sqrt(8) * np.pi**2)
    lf = np.log(np.maximum(fe, 1e-300))
    fint = PchipInterpolator(np.log(eps), fe, extrapolate=False)
    k = int(np.searchsorted(eps, eps[0] * 10.0))
    slope0 = float(np.log(fe[k] / fe[0]) / np.log(eps[k] / eps[0]))   # f ~ eps^slope0 at the edge

    def f(E):
        e = E_max - np.asarray(E, float)
        le = np.log(np.maximum(e, 1e-300))
        out = np.nan_to_num(fint(le), nan=0.0)
        low = (e > 0) & (le < np.log(eps[0]))
        out = np.where(low, fe[0] * np.exp(slope0 * (le - np.log(eps[0]))), out)
        out = np.where(le > np.log(eps[-1]), fe[-1], out)
        return np.where(e > 0, out, 0.0)
    f.eps, f.values = eps, fe
    return f


def density_from_mode2(m):
    """Truncated stellar density rho_*(r) (callable, 0 beyond r_t) of a solved Mode II model."""
    # rho is a smooth function of psi (exactly so for an isotropic model; ~psi^n at the edge),
    # and psi(r) is smooth through r_t, so interpolate ln rho(ln psi) and psi(r) separately:
    # a direct ln rho(ln r) spline is poor near r_t, where ln rho -> -inf.
    r, rho, psi = np.asarray(m.r), np.asarray(m.rho), np.asarray(m.psi)
    ok = (r < m.r_t) & (rho > 0) & (psi > 0)
    rt, rho0 = float(m.r_t), float(rho[ok][0])
    sp_rho = PchipInterpolator(np.log(psi[ok][::-1]), np.log(rho[ok][::-1]), extrapolate=True)
    sel = r < 1.5 * rt
    sp_psi = CubicSpline(np.log(r[sel]), psi[sel])

    def rho_star(x):
        x = np.asarray(x, float)
        p = sp_psi(np.log(np.clip(x, r[0], rt)))
        v = np.exp(sp_rho(np.log(np.maximum(p, 1e-300))))
        v = np.where(x <= r[0], rho0, v)
        return np.where((x < rt) & (p > 0), v, 0.0)
    rho_star.r_t = rt
    return rho_star


def plummer_halo(M, a, r_trunc=np.inf):
    """Cored (Plummer) dark halo of total mass M (untruncated) and scale a; zero beyond r_trunc."""
    c = 3 * M / (4 * np.pi * a**3)
    return lambda r: np.where(np.asarray(r) < r_trunc, c * (1 + (np.asarray(r) / a) ** 2) ** -2.5, 0.0)


def cusp_density(rho_c, r_infl, gamma=1.75, outer=4.0):
    """Bahcall-Wolf cusp added to the fixed density when a BH is present:
        rho_cusp = rho_c (r/r_infl)^-gamma (1 + r/r_infl)^-(outer - gamma),
    i.e. r^-7/4 inside r_infl (Binney 8.38b) and r^-outer outside, so its mass is finite and
    it does not alter rho_* beyond a few r_infl. rho_c: density scale (default rho_*(0))."""
    return lambda r: rho_c * (np.asarray(r) / r_infl) ** -gamma * (1 + np.asarray(r) / r_infl) ** -(outer - gamma)


def _nested_excess(rho_star, r_t, M_bh, dm, cusp_norm, r_cut_fac, r_infl, join_fac, rmin, rmax, n, N):
    """Density excess rho_nested - rho_* of the nested BH model, tapered by
    exp[-(r / (join_fac r_infl))^2]; r^-7/4 continuation inside the tabulated range."""
    Mn = build_mode1(rho_star, r_t, M_bh=M_bh, rho_dm=dm, bh_mode="nested", cusp_norm=cusp_norm,
                     r_cut_fac=r_cut_fac, N=N, rmin=rmin, rmax=rmax, n=n)
    rg = np.geomspace(1e-4 * r_infl, min(4 * join_fac * r_infl, 0.9 * r_t), 90)
    rn = Mn.moments(rg, nv=160)["rho"]
    x = rn - rho_star(rg)
    lx = PchipInterpolator(np.log(rg), x, extrapolate=False)
    x0, r0 = float(x[0]), float(rg[0])
    rj = join_fac * r_infl

    def rho_x(r):
        r = np.asarray(r, float)
        lr = np.log(np.maximum(r, 1e-300))
        v = np.nan_to_num(lx(lr), nan=0.0)
        v = np.where(r < r0, x0 * (np.maximum(r, 1e-300) / r0) ** -1.75, v)
        return np.maximum(v, 0.0) * np.exp(-(r / rj) ** 2)
    return rho_x


def _sigma0_sq(rho_star, pot, r_t):
    """Central 1D velocity dispersion squared of the isotropic model without the BH (Jeans)."""
    r = np.geomspace(pot.r[0] * 10, r_t * (1 - 1e-9), 4000)
    rho = rho_star(r)
    return float(np.trapezoid(rho * pot.mass(r) / r, np.log(r)) / rho[0])


def _bw_cusp(rho_star, r_t, r_infl, cusp_norm, q=4.0, gamma=1.75):
    """Bahcall-Wolf cusp on the fixed density (Binney §8.2, eq. 8.38b with the 8.40
    normalisation: rho_0 = rho_* at r_0 = r_infl), applied as a factor on rho_*:
        rho = rho_*(r) [1 + (c (r/r_infl)^(-gamma))^q]^(1/q),   c = cusp_norm.
    Inside r_infl (where rho_* is ~ its central value) this is c rho_c (r/r_infl)^(-gamma); outside,
    the excess falls as rho_* (r/r_infl)^(-gamma q), so the added stellar mass is a few M_bh and
    rho = rho_* wherever the star counts can see it. Returns the excess rho - rho_*.

    gamma = 7/4 is the single-mass Bahcall-Wolf slope. With a mass spectrum the lighter stars (our
    tracers) form shallower cusps, down to about 3/2 (Bahcall & Wolf 1977), so the slope is a free
    parameter of the black-hole models (THEORY §23). An isotropic f >= 0 around a point mass needs
    gamma > 1/2 (Tremaine et al. 1994)."""
    rs = rho_star_safe(rho_star, r_t, zero_out=True)

    def rho_x(r):
        r = np.asarray(r, float)
        y = cusp_norm * (np.maximum(r, 1e-300) / r_infl) ** -gamma
        fac = np.where(y > 1, y * (1.0 + y ** -q) ** (1.0 / q), (1.0 + y ** q) ** (1.0 / q))
        return rs(r) * (fac - 1.0)
    return rho_x


def build_mode1(rho_star, r_t, ra=np.inf, alpha=0.0, M_bh=0.0, rho_dm=None, bh_mode="bw",
                cusp_norm=1.0, r_cut_fac=3.0, join_fac=5.0, join_k=None, N=160, rmin=1e-6, rmax=1e4, n=6000):
    """Fixed-density model. rho_star: callable, zero for r >= r_t. ra = inf -> isotropic.
    M_bh: black-hole mass (model units). rho_dm: callable dark-matter density (or None).

    bh_mode = "bw" (default): rho_* plus a Bahcall-Wolf cusp (_bw_cusp, q = 2) that joins rho_* at
        r_join = k G M_bh / sigma0^2 (amplitude x cusp_norm), f1 inverted in
        Phi[rho_* + cusp + rho_DM] - M_bh/r. r_infl = G M_bh / sigma0^2 is where the BH's gravity takes
        over; k >= 1 is the smallest value (steps of 2^(1/4), up to 8) for which the isotropic f1 is
        nowhere negative, unless join_k is given. Cusp mass ~0.03-1 M_bh.
    bh_mode = "bw_2m" (the "bw" of 2026-12-08 to 12-14, kept to reproduce old numbers): joins at
        M_*(<r) = 2 M_bh with q = 4. In a cored cluster that radius is many times G M_bh / sigma0^2: the cusp
        held ~3.4 M_bh, raised the central surface density several-fold and LOWERED the central dispersion.
        Some cusp is compulsory: an isotropic f >= 0 around a point mass needs rho to rise at least
        as r^(-1/2) (Tremaine et al. 1994); the relaxed form is the BW r^(-7/4) cusp. Its excess
        mass is a few M_bh, and rho = rho_* outside ~r_infl, as the brief requires.
    bh_mode = "fixed_rho" (superseded, kept for comparison): the target density is rho_* + rho_x, where rho_x is the
        density excess that the nested (Binney §3.1.7) model develops around the BH, tapered
        to zero by join_fac * r_infl (_nested_excess); f1 is then inverted in
        Phi_tot = Phi[rho_* + rho_x + rho_DM] - M_bh/r. NOT mass-conserving: the nested model's
        inner excess comes from stars moved inward from larger radii (its outer density drops),
        but here the outer rho_* is kept, so the stars are counted twice (excess ~ 14 M_bh at
        mu = 0.2%, 30 M_bh at 5%). Do not use for BH limits.
        Deep in the BH's well the inversion gives f ~ eps^(1/4) by itself. A simple
        power-law cusp falling off fast outside r_infl does NOT work: with a flat core
        where the BH still dominates Phi, the isotropic f turns negative (tested).
    bh_mode = "nested": Binney §3.1.7 nesting (NestedDF): f_cl(E2) + tapered f_BW(E1), with
        cusp_norm scaling eq. (8.40) at r_infl and r_cut = r_cut_fac r_infl. Changes the outer
        density (it pulls the cluster inwards) and is kept for comparison.
    """
    if bh_mode == "bw" and M_bh > 0 and join_k is None:
        for join_k in 2.0 ** (np.arange(13) / 4):
            Mk = build_mode1(rho_star, r_t, M_bh=M_bh, rho_dm=rho_dm, cusp_norm=cusp_norm, join_k=float(join_k),
                             rmin=rmin, rmax=rmax, n=n)
            if Mk.g_neg >= -1e-6:
                break
    zero = lambda r: np.zeros_like(np.asarray(r, float))
    dm = rho_dm if rho_dm is not None else zero
    M = Mode1Model()
    M.rho_star, M.r_t, M.ra, M.alpha, M.M_bh, M.bh_mode = rho_star, float(r_t), ra, alpha, M_bh, bh_mode
    pot_star = SphericalPotential.from_density(rho_star_safe(rho_star, r_t, zero_out=True), rmin=rmin, rmax=rmax, n=n)
    M.M_star = float(pot_star.mass(r_t))
    rho0 = float(rho_star(np.array([rmin * 10]))[0])
    W_cl = float(pot_star.phi(r_t) - pot_star.phi(rmin))       # depth of the cluster's own well
    cusp = zero
    M.r_infl = 0.0
    if M_bh > 0:
        rr = np.geomspace(rmin * 10, r_t, 4000)
        M.r_infl = float(np.interp(2 * M_bh, pot_star.mass(rr), rr))   # M_*(<r_infl) = 2 M_bh
        if bh_mode == "bw":
            M.r_infl = M_bh / _sigma0_sq(rho_star, pot_star, r_t)
            M.join_k, M.r_join = float(join_k), float(join_k) * M.r_infl
            cusp = _bw_cusp(rho_star, r_t, M.r_join, cusp_norm, q=2.0)
        elif bh_mode == "bw_2m":
            cusp = _bw_cusp(rho_star, r_t, M.r_infl, cusp_norm)
        elif bh_mode == "fixed_rho":
            cusp = _nested_excess(rho_star, r_t, M_bh, dm, cusp_norm, r_cut_fac, M.r_infl,
                                  join_fac, rmin, rmax, n, N)
    target = (lambda r: rho_star(r) + cusp(r)) if M_bh > 0 and bh_mode in ("fixed_rho", "bw", "bw_2m") else rho_star
    target_safe = rho_star_safe(target, r_t)
    tot = lambda r: rho_star_safe(rho_star, r_t, zero_out=True)(r) + cusp(r) + dm(r)
    pot_cl = SphericalPotential.from_density(tot, rmin=rmin, rmax=rmax, n=n)
    lr = np.linspace(np.log(rmin * 10), np.log(r_t), 4000)
    rr_ = np.exp(lr)
    M.M_cusp = float(np.trapezoid(4 * np.pi * rr_ ** 3 * cusp(rr_), lr))    # stellar excess over rho_*
    M.M_dm_rt = float(pot_cl.mass(r_t) - pot_star.mass(r_t)) - M.M_cusp
    if M_bh > 0 and bh_mode in ("fixed_rho", "bw", "bw_2m"):
        pot = SphericalPotential.from_density(tot, extra_mass=lambda r: M_bh * np.ones_like(r),
                                              rmin=rmin, rmax=rmax, n=n)
    else:
        pot = pot_cl
    E_max = float(pot.phi(r_t))
    eps_max = E_max - float(pot.phi(pot.r[0]))
    h = h_isotropic() if not np.isfinite(ra) or alpha == 0 else h_cuddeford_louis(ra, alpha, E_max=E_max)
    f_ref = eddington_psi(target, pot, E_max, r_t, psi_min=1e-5 * W_cl)
    if np.isfinite(ra) and alpha != 0:
        g = volterra(target_safe, pot, h, E_max=E_max, N=N, f_ref=f_ref,
                     end_frac=min(1e-6, 1e-5 * W_cl / eps_max))
        M.inv_residual = float(np.max(np.abs(g.residual)))
        gv = g.values
    else:
        g, M.inv_residual, gv = f_ref, 0.0, f_ref.values
    M.g_neg = float(np.min(gv) / np.max(np.abs(gv)))
    M.pot_cl, M.g = pot_cl, g
    if M_bh > 0 and bh_mode == "nested":
        pot_tot = SphericalPotential.from_density(tot, extra_mass=lambda r: M_bh * np.ones_like(r),
                                                  rmin=rmin, rmax=rmax, n=n)
        A = cusp_norm * rho0 / np.pi * (M.r_infl / (2 * M_bh)) ** 1.5 * (M.r_infl / M_bh) ** 0.25  # Binney 8.40
        M.r_cut = r_cut_fac * M.r_infl
        df = NestedDF(g, h, float(pot_tot.phi(r_t)), pot_cl, pot_tot, M_bh=M_bh, A_bw=A, r_cut=M.r_cut)
        M.pot = pot_tot
    else:
        df = NestedDF(g, h, E_max)
        M.pot = pot
    M.df, M.E_max = df, df.E_max
    M.r = np.geomspace(rmin * 10, r_t, 400)
    return M


def rho_star_safe(rho_star, r_t, zero_out=False):
    """Inversion helpers take log rho: keep rho > 0 (tiny floor; beyond r_t it is never used
    because E_max = Phi(r_t)). zero_out=True: exactly 0 beyond r_t (for Poisson)."""
    def f(r):
        r = np.asarray(r, float)
        v = np.maximum(rho_star(np.minimum(r, r_t * (1 - 1e-9))), 1e-300)
        return np.where(r < r_t, v, 0.0) if zero_out else v
    return f
