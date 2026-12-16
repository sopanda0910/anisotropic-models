"""Mode II: self-consistent, tidally truncated models from a DF (THEORY §5).   G = 1.

Conventions: relative potential psi = Phi_t - Phi (> 0 inside the tidal radius r_t) and
relative energy eps = psi - v^2/2. Internally the DF machinery uses E = -eps with
E_max = 0, i.e. the potential is shifted so that Phi(r_t) = 0 and Phi = -psi.

Poisson's equation with x = ln r:
    d^2 psi/dx^2 + d psi/dx = -4 pi r^2 [rho_*(r, psi) + rho_extra(r)]
integrated outward from psi(0) = W0 (fixed-step RK4 in x). rho_* is the DF integrated
over velocity at (r, psi); it depends on r explicitly when f depends on L.
The integration continues past r_t (where rho_* = 0) so that an extra component
(e.g. a dark halo, THEORY §11) is included in the outer potential; beyond the last grid
point the potential is Keplerian.

Velocity units: the energy part sets the scale (sigma = 1 for lowered isothermal models).
Length unit: by default (normalise=True) the amplitude of f1 is rescaled so that the King
radius r0 = sqrt(9 sigma^2 / (4 pi G rho0)) = 1, i.e. rho0 = 9/(4 pi). All lengths (r_a,
r_t, ...) are then in units of r0, as in LIMEPY. (Valid when h = 1 at L = 0, which holds
for every centrally isotropic family.) Physical scaling is applied at fitting time.

Central black hole (M_bh > 0, THEORY §11.3). The BH enters as an exact Kepler term,
    psi(r) = psi_*(r) + M_bh / r,
and Poisson is integrated for psi_* only (stars + extra density), with psi_*(0) = W0.
So W0 is the depth of the cluster's own potential at the centre, excluding the BH's 1/r
term, and M_bh -> 0 recovers the BH-free model exactly. The energy part is replaced by
f1_bh_cusp(f1, eps_b = W0, p) (Bahcall-Wolf for p = 1/4) because the lowered isothermal
e^eps diverges in the 1/r well. The integration starts well inside the BH's sphere of
influence, at r ~ 1e-6 M_bh/W0. The length unit stays the BH-free one: rho0 is the density
the DF has at psi = W0 without the BH, and r0 = sqrt(9/(4 pi rho0)) = 1 when normalised.
`solve_mode2_bh` fixes the mass ratio mu = M_bh / M_* instead of M_bh.
"""
import numpy as np

from .potential import SphericalPotential
from .df import DF, f1_bh_cusp
from .quad import eta_rule, v_rule
from . import moments as _mom
from . import project as _proj

_GL = {}


def _gl01(n):
    """Cached Gauss-Legendre nodes and weights on [0, 1]."""
    if n not in _GL:
        x, w = np.polynomial.legendre.leggauss(n)
        _GL[n] = (0.5 * (x + 1), 0.5 * w)
    return _GL[n]


def rho_star(df, r, psi, nv=64, neta=32):
    """Stellar density at radius r where the relative potential is psi. Stars with
    E = v^2/2 - psi < E_max exist (E_max = 0 for truncated models; E_max > 0 for models
    with potential escapers, e.g. SPES, whose density extends beyond psi = 0)."""
    E_max = getattr(df, "E_max", 0.0)
    if psi + E_max <= 0:
        return 0.0
    vmax = np.sqrt(2 * (psi + E_max))
    v, dv = v_rule(vmax, nv, psi, getattr(df, "eps_break", None))
    eta, deta = eta_rule(6, 7)
    E = 0.5 * v * v - psi
    L = r * v[:, None] * np.sin(eta)[None, :]
    f = df(np.broadcast_to(E[:, None], L.shape), L)
    return float(4 * np.pi * np.sum((v * v * dv)[:, None] * (np.sin(eta) * deta)[None, :] * f))


class Mode2Model:
    """Result of `solve_mode2`. Attributes: r, psi, rho, mass, r_t, truncated, pot, df, W0."""

    def moments(self, r, **kw):
        return _mom.moments(self.df, self.pot, r, **kw)

    def project(self, R, nr=300):
        """Projected density and velocity dispersions at projected radii R (model units); nr radii in the line-of-sight integral."""
        edge = getattr(self, "r_edge", self.r_t)
        rg = np.geomspace(self.r[1], edge * 0.999 if self.truncated else self.r[-1], nr)
        m = self.moments(rg)
        return _proj.project(rg, m["rho"], m["rho_sr2"], m["beta"], R)

    @property
    def r_half(self):
        """Half-mass radius of the stars."""
        ms = self.mass_star
        return float(np.interp(0.5 * ms[-1], ms, self.r))

    def __repr__(self):
        return (f"Mode2Model(W0={self.W0}, r_t={self.r_t:.4g}, r_h={self.r_half:.4g}, "
                f"M*={self.mass_star[-1]:.4g}, truncated={self.truncated})")


def solve_mode2(f1, h, W0, rho_extra=None, x0=-5.0, dx=0.01, x_max=12.0, beyond=4.0,
                nv=64, neta=32, h_builder=None, n_iter=6, tol=1e-4, verbose=False,
                normalise=True, M_bh=0.0, bh_p=0.25, eps_b=None, _df=None, E_max=0.0):
    """Integrate a self-consistent model.

    f1, h: energy part and anisotropy factor (callables of E, (E, L)), with E = -eps.
    W0: central relative potential psi(0) (in units of sigma^2 for lowered isothermal f1).
    rho_extra: optional extra density rho_x(r) (dark matter), not part of the DF.
    h_builder: for potential-dependent factors (circularity): a function pot -> h.
        The model is then iterated (Binney p. 139): pot_n -> h_n -> model_{n+1}.
    beyond: continue the integration for `beyond` e-folds in r past r_t.
    M_bh: central black-hole mass (model units, G = 1). bh_p: cusp exponent of f ~ eps^p
        inside the BH's well (1/4 = Bahcall-Wolf). eps_b: where the cusp starts (default W0).
    _df: a ready DF object (callable (E, L) with E_max = 0), used instead of DF(f1, h);
        f1 and h are then ignored and no normalisation is applied (gcdf.multimass).
    E_max: energy above which f = 0. 0 for truncated models. E_max > 0 for models with
        potential escapers (SPES): r_t is then still the radius where psi = 0 (r_crit, the
        edge of the bound stars) and r_edge > r_t the radius where psi = -E_max, beyond
        which the density is zero.
    """
    if normalise:
        rho0_raw = rho_star(DF(f1, lambda E, L: np.ones(np.broadcast(E, L).shape)), 1e-12, W0, nv, neta)
        scale = (9 / (4 * np.pi)) / rho0_raw
        f1_raw = f1
        f1 = lambda E, f1_raw=f1_raw, scale=scale: scale * f1_raw(E)
    f1_nobh = f1
    if M_bh > 0:
        f1 = f1_bh_cusp(f1, W0 if eps_b is None else eps_b, bh_p)
        x0 = min(x0, float(np.log(1e-6 * M_bh / W0)))
    bh = dict(M_bh=M_bh, bh_p=bh_p, eps_b=eps_b)
    if h_builder is not None:
        model = solve_mode2(f1, (lambda E, L: np.ones(np.broadcast(E, L).shape)), W0,
                            rho_extra, x0, dx, x_max, beyond, nv, neta, normalise=False, **bh)
        hist = [model.r_t]
        for it in range(n_iter):
            hh = h_builder(model.pot)
            new = solve_mode2(f1, hh, W0, rho_extra, x0, dx, x_max, beyond, nv, neta,
                              normalise=False, **bh)
            change = abs(new.r_t / model.r_t - 1)
            hist.append(new.r_t)
            model = new
            if verbose:
                print(f"  iteration {it+1}: r_t = {new.r_t:.6g} (change {change:.2e})")
            if change < tol:
                break
        model.iterations = hist
        model.h = hh
        return model

    df = _df if _df is not None else DF(f1, h, E_max=E_max)
    rx = rho_extra if rho_extra is not None else (lambda r: 0.0)

    # y = (psi_*, dpsi_*/dx); total psi = psi_* + M_bh / r
    def rhs(x, y):
        r = np.exp(x)
        return np.array([y[1], -y[1] - 4 * np.pi * r * r * (rho_star(df, r, y[0] + M_bh / r, nv, neta) + rx(r))])

    r_start = np.exp(x0)
    if M_bh > 0:
        # deep in the BH's well rho ~ r^-gamma, gamma = 3/2 + p, so M_*(r) = 4 pi rho r^3/(3 - gamma)
        rho_s = rho_star(df, r_start, W0 + M_bh / r_start, nv, neta) + rx(r_start)
        y = np.array([W0, -4 * np.pi * rho_s * r_start**2 / (1.5 - bh_p)])
    else:
        # psi ~ W0 - (2 pi/3) rho0 r^2 near the centre
        rho_s = rho_star(df, r_start, W0, nv, neta) + rx(r_start)
        y = np.array([W0 - 2 * np.pi / 3 * rho_s * r_start**2, -4 * np.pi / 3 * rho_s * r_start**2])
    ptot = lambda x, y: y[0] + M_bh * np.exp(-x)
    xs, ys, rhos = [x0], [y.copy()], [rho_star(df, r_start, ptot(x0, y), nv, neta)]
    x = x0
    x_t = None
    while x < x_max:
        k1 = rhs(x, y)
        k2 = rhs(x + dx / 2, y + dx / 2 * k1)
        k3 = rhs(x + dx / 2, y + dx / 2 * k2)
        k4 = rhs(x + dx, y + dx * k3)
        y_new = y + dx / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        p_old, p_new = ptot(x, y), ptot(x + dx, y_new)
        if x_t is None and p_new <= 0:
            # linear interpolation of the zero crossing
            x_t = x + dx * p_old / (p_old - p_new)
        x += dx
        y = y_new
        xs.append(x); ys.append(y.copy())
        rhos.append(rho_star(df, np.exp(x), p_new, nv, neta) if p_new > -E_max else 0.0)
        if x_t is not None and x > x_t + beyond and p_new <= -E_max:
            break
    xs = np.array(xs); ys = np.array(ys); rhos = np.array(rhos)
    r = np.exp(xs)
    psi = ys[:, 0] + M_bh / r
    mass = -r * ys[:, 1] + M_bh                # M = -r^2 dpsi/dr = -r dpsi/dx (+ BH)
    # stellar mass alone
    from scipy.integrate import cumulative_trapezoid
    mstar = cumulative_trapezoid(4 * np.pi * r**3 * rhos, xs, initial=0.0) + 4 * np.pi / 3 * r[0]**3 * rhos[0]

    m = Mode2Model()
    m.W0, m.df, m.r, m.psi, m.rho, m.mass, m.mass_star = W0, df, r, psi, rhos, mass, mstar
    m.truncated = x_t is not None
    m.r_t = float(np.exp(x_t)) if m.truncated else float(r[-1])
    m.E_max = float(E_max)
    if E_max > 0:
        cross = np.where(psi <= -E_max)[0]
        m.r_edge = float(np.interp(-E_max, -psi[cross[0] - 1:cross[0] + 1], r[cross[0] - 1:cross[0] + 1])) \
            if cross.size else float(r[-1])
    else:
        m.r_edge = m.r_t
    if M_bh > 0:
        # core density without the BH cusp: the BH-free DF at psi = W0 (h = 1 at L = 0)
        m.rho0 = rho_star(DF(f1_nobh, lambda E, L: np.ones(np.broadcast(E, L).shape)), 1e-12, W0, nv, neta)
    else:
        m.rho0 = rhos[0]
    m.r0 = float(np.sqrt(9 / (4 * np.pi * m.rho0)))
    m.M_bh = float(M_bh)
    m.bh_p = bh_p
    m.r_infl = _r_infl(m) if M_bh > 0 else 0.0
    # potential (Phi = -psi), Keplerian extension beyond the grid
    r_ext = np.geomspace(r[-1] * 1.05, r[-1] * 1e4, 200)
    Mend = mass[-1]
    psi_ext = psi[-1] + Mend * (1 / r_ext - 1 / r[-1])
    rr = np.concatenate([r, r_ext])
    phi = -np.concatenate([psi, psi_ext])
    MM = np.concatenate([mass, np.full_like(r_ext, Mend)])
    m.pot = SphericalPotential(rr, phi, MM, phi_inf=-(psi[-1] - Mend / r[-1]))
    return m


def solve_spes(W0, B, eta, D=3.0, h=None, n_fix=8, tol=1e-4, verbose=False, **kw):
    """SPES model (Claydon et al. 2019): lowered-isothermal bound stars plus an isothermal
    tail of potential escapers (gcdf.df.f1_spes). The escaper density never vanishes in an
    isolated potential, so the model is stopped at r_edge = D r_crit (Claydon et al. use a
    stop radius D r_crit in projection): the DF is cut at E_cut = -psi(D r_crit), found by
    fixed-point iteration (the escapers carry little mass, so it converges fast).
    Returns the Mode2Model with attributes B, eta, D, E_cut, r_crit (= r_t), r_edge, f_pe
    (mass fraction with E > 0) and m_bound."""
    from .df import f1_spes, h_isotropic
    f1 = f1_spes(B, eta)
    h = h if h is not None else h_isotropic()
    E_cut = 0.5 * W0                  # first guess
    for it in range(n_fix):
        m = solve_mode2(f1, h, W0, E_max=E_cut, **kw)
        psi_D = float(np.interp(np.log(D * m.r_t), np.log(m.pot.r), -m.pot.phi_grid))
        new = max(-psi_D, 1e-6)
        if verbose:
            print(f"  SPES iteration {it + 1}: E_cut = {new:.6g}, r_crit = {m.r_t:.5g}, r_edge = {m.r_edge:.5g}")
        if abs(new / E_cut - 1) < tol:
            E_cut = new
            break
        E_cut = new
    m = solve_mode2(f1, h, W0, E_max=E_cut, **kw)
    m.B, m.eta, m.D, m.E_cut, m.r_crit = B, eta, D, E_cut, m.r_t
    # mass in potential escapers (E > 0): bound mass from the DF restricted to E <= 0
    from .df import DF
    bound = DF(m.df.f1, h, E_max=0.0)       # the normalised f1 actually used
    rho_b = np.array([rho_star(bound, ri, pi) for ri, pi in zip(m.r, m.psi)])
    from scipy.integrate import cumulative_trapezoid
    mb = cumulative_trapezoid(4 * np.pi * m.r**3 * rho_b, np.log(m.r), initial=0.0)[-1]
    m.m_bound = float(mb)
    m.f_pe = float(1 - mb / m.mass_star[-1])
    return m


def _r_infl(m):
    """Sphere-of-influence radius: where the enclosed stellar mass equals 2 M_bh
    (the usual mass-based definition, Merritt 2004)."""
    i = np.searchsorted(m.mass_star, 2 * m.M_bh)
    if i >= m.r.size:
        return float(m.r[-1])
    return float(np.interp(2 * m.M_bh, m.mass_star, m.r))


def solve_mode2_bh(f1, h, W0, mu_bh, n_fix=6, tol=1e-4, verbose=False, **kw):
    """solve_mode2 with a fixed black-hole mass fraction mu_bh = M_bh / M_*.
    Fixed-point iteration on M_bh (M_* changes little with a small BH)."""
    m = solve_mode2(f1, h, W0, **kw)
    if mu_bh <= 0:
        return m
    # Secant iteration on g(M) = M / M_*(M) - mu. At fixed W0 the BH's GM/r term deepens the
    # whole well, so M_* grows with M_bh (strongly for mu >~ 1%); plain fixed-point
    # iteration then converges slowly or not at all.
    g = lambda mm: mm.M_bh / mm.mass_star[-1] - mu_bh
    M_a = mu_bh * m.mass_star[-1]
    m_a = solve_mode2(f1, h, W0, M_bh=M_a, **kw)
    M_b = mu_bh * m_a.mass_star[-1]
    m_b = solve_mode2(f1, h, W0, M_bh=M_b, **kw)
    for it in range(n_fix):
        ga, gb = g(m_a), g(m_b)
        if verbose:
            print(f"  M_bh iteration {it + 1}: M_bh = {M_b:.6g}, M_* = {m_b.mass_star[-1]:.6g}, mu = {M_b / m_b.mass_star[-1]:.6g}")
        if abs(gb / mu_bh) < tol:
            break
        M_new = M_b - gb * (M_b - M_a) / (gb - ga) if gb != ga else mu_bh * m_b.mass_star[-1]
        M_new = float(np.clip(M_new, 0.2 * M_b, 5 * M_b))
        M_a, m_a = M_b, m_b
        M_b = M_new
        m_b = solve_mode2(f1, h, W0, M_bh=M_b, **kw)
    m = m_b
    m.mu_bh = m.M_bh / m.mass_star[-1]
    return m


# ------------------------------------------------------------------ diagnostics
def anisotropy_diagnostics(model, nr=200):
    """Global diagnostics: beta at the centre and at r_h, max beta, the radial-orbit-
    instability indicator xi = 2 K_r / K_t (Fridman-Polyachenko; unstable if >~ 1.7),
    and the minimum of f along a (E, L) grid (positivity)."""
    r = np.geomspace(model.r[1], model.r_t * 0.995, nr)
    mo = model.moments(r)
    w = 4 * np.pi * r**3          # dV / dln r
    Kr = 0.5 * np.trapezoid(w * mo["rho_sr2"], np.log(r))
    Kt = 0.5 * np.trapezoid(w * mo["rho_st2"], np.log(r))
    rh = model.r_half
    out = {
        "beta_centre": float(mo["beta"][0]),
        "beta_rh": float(np.interp(np.log(rh), np.log(r), mo["beta"])),
        "beta_max": float(np.nanmax(mo["beta"])),
        "beta_min": float(np.nanmin(mo["beta"])),
        "xi_2Kr_over_Kt": float(2 * Kr / Kt),
        "roi_unstable_flag": bool(2 * Kr / Kt > 1.7),
    }
    out["f_min"] = positivity(model.df, model.pot)
    out["moments"] = mo
    return out


def positivity(df, pot, nE=80, nc=60):
    """Minimum of f over a grid of bound (E, c = L/Lc(E)). Negative => unphysical."""
    E_lo = float(pot.phi(pot.r[0]))
    Es = E_lo + (df.E_max - E_lo) * np.linspace(0.001, 0.999, nE)
    Lc = pot.Lc_of_E(Es)
    c = np.linspace(0, 1, nc)
    EE = np.repeat(Es[:, None], nc, 1)
    LL = Lc[:, None] * c[None, :]
    return float(np.min(df(EE, LL)))
