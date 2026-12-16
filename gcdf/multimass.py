"""Multi-mass Mode II models (THEORY §14, T.30-T.32): mass segregation and partial energy
equipartition, following LIMEPY's conventions (Gieles & Zocchi 2015, GZ15, Sect. 2.3).

Components j = 1..N with stellar mass m_j and total mass M_j (from a present-day mass
function). Component j has the same functional form of DF as a single-mass model, but in
the scaled energy eps/s_j^2:
    f_j(E, L) = c_j f1(E / s_j^2) h_j(E, L),     s_j^2 = mu_j^(-2 delta),  mu_j = m_j / m_mean,
with m_mean = sum M_j / sum N_j (LIMEPY 'global' mean mass) and delta = 1/2 by default
(heavier stars are colder; delta = 1/2 is the equipartition-like scaling of GZ15).
Michie-type anisotropy radii scale as r_a,j = r_a mu_j^eta (GZ15 eq. 25); the Michie factor
of component j is exp(-L^2 / (2 r_a,j^2 s_j^2)).

Because the density is linear in f, the multi-mass model is solved by the unchanged Mode II
integrator with the composite DF f = sum_j f_j. The amplitudes c_j set the central density
fractions alpha_j = rho_j(0)/rho(0) (sum alpha_j = 1; total rho(0) = 9/(4 pi), so r0 = 1 for
the mean-mass velocity scale s = 1). The alpha_j are found by LIMEPY's iteration
    alpha_j <- alpha_j (M_j,target / M_j,model)^(1/2),  renormalised,
until the model's component mass fractions match the targets.

Observables: each observed tracer population (e.g. giants for LOS velocities, faint main
sequence stars for HST PMs) is assigned a stellar mass, and its kinematics are those of the
component with that mass, computed in the total potential (`MultiMassModel.component`).
"""
import numpy as np

from .df import DF, f1_lowered_isothermal, h_isotropic
from .selfconsistent import solve_mode2, rho_star
from . import moments as _mom
from . import project as _proj


class CompositeDF:
    """f(E, L) = sum_j f_j(E, L). Behaves like a gcdf.df.DF (E_max, __call__)."""

    def __init__(self, comps, E_max=0.0):
        self.comps, self.E_max = comps, E_max
        self.eps_break = None

    def __call__(self, E, L):
        return sum(c(E, L) for c in self.comps)


class ComponentView:
    """One mass component of a solved multi-mass model: its own DF in the total potential.
    Offers the same interface as Mode2Model for moments/projection/ShapeCurves."""

    def __init__(self, parent, j):
        self.parent, self.j = parent, j
        self.df = parent.comp_dfs[j]
        self.pot = parent.pot
        self.r = parent.r
        self.r_t = parent.r_t
        self.truncated = parent.truncated
        self.m = parent.mj[j]
        self.rho = parent.rho_j[j]
        self.mass_star = parent.mass_j[j]
        self.rho0 = parent.rho_j[j][0]

    def moments(self, r, **kw):
        return _mom.moments(self.df, self.pot, r, **kw)

    def project(self, R, nr=300):
        """Projected density and velocity dispersions of this mass component at projected radii R (model units)."""
        rg = np.geomspace(self.r[1], self.r_t * 0.999 if self.truncated else self.r[-1], nr)
        m = self.moments(rg)
        return _proj.project(rg, m["rho"], m["rho_sr2"], m["beta"], R)

    @property
    def r_half(self):
        ms = self.mass_star
        return float(np.interp(0.5 * ms[-1], ms, self.r))


class MultiMassModel:
    """Result of solve_multimass. Attributes as Mode2Model (r, psi, rho, mass, pot, r_t, ...)
    plus mj, Mj_target, Mj (model), alpha, mu, s2j, rho_j (component densities on r),
    mass_j (cumulative component masses), comp_dfs, iterations."""

    def component(self, j):
        return ComponentView(self, j)

    def component_for_mass(self, m):
        """Index of the component whose stellar mass is closest (in log) to m."""
        return int(np.argmin(np.abs(np.log(self.mj / m))))

    def moments(self, r, **kw):
        return _mom.moments(self.df, self.pot, r, **kw)

    @property
    def r_half(self):
        ms = self.mass_star
        return float(np.interp(0.5 * ms[-1], ms, self.r))


def component_scales(mj, Mj, delta=0.5):
    """(mu_j, sigma_j^2, mean mass): mu_j = m_j / mean mass, and sigma_j^2 = mu_j^(-2 delta); delta = 0.5 is equipartition-like."""
    mj, Mj = np.asarray(mj, float), np.asarray(Mj, float)
    m_mean = Mj.sum() / (Mj / mj).sum()
    mu = mj / m_mean
    return mu, mu ** (-2 * delta), m_mean


def _component_profiles(comps, m, stride=1):
    """Component densities rho_j(r) and cumulative masses on the model grid (computed on
    every `stride`-th point and interpolated in ln rho)."""
    from scipy.integrate import cumulative_trapezoid
    idx = np.unique(np.concatenate([np.arange(0, m.r.size, stride), [m.r.size - 1]]))
    xs = np.log(m.r)
    rho_j, mass_j = [], []
    for c in comps:
        sub = np.array([rho_star(c, m.r[i], m.psi[i]) if m.psi[i] > 0 else 0.0 for i in idx])
        pos = sub > 0
        full = np.zeros(m.r.size)
        if pos.sum() > 1:
            inside = m.r <= m.r[idx][pos][-1]
            full[inside] = np.exp(np.interp(xs[inside], xs[idx][pos], np.log(sub[pos])))
        rho_j.append(full)
        mass_j.append(cumulative_trapezoid(4 * np.pi * m.r**3 * full, xs, initial=0.0) + 4 * np.pi / 3 * m.r[0] ** 3 * full[0])
    return np.array(rho_j), np.array(mass_j)


def solve_multimass(mj, Mj, W0, g=1.0, delta=0.5, ra=None, eta=0.0, h_for=None,
                    n_iter=80, tol=1e-10, tol_coarse=1e-6, verbose=False, **kw):
    """Multi-mass lowered isothermal (optionally anisotropic) Mode II model.

    mj, Mj: stellar masses and total masses of the components (any units; only ratios matter).
    W0: central potential in units of s^2 (mean-mass velocity scale).
    ra: Michie anisotropy radius for the mean mass (r_a,j = ra mu_j^eta); or
    h_for(j, s2j, mu_j) -> h_j(E, L): any anisotropy factor per component (overrides ra).
    Converges when the mean-square difference of the mass fractions (LIMEPY's 'mse'
    criterion) is below tol. Two stages for speed: coarse integration (dx = 0.04, nv = 40)
    until mse < tol_coarse, then full resolution. Strongly segregated models (heavy
    components with W0/s_j^2 >~ 20) are very sensitive to the mass fractions, hence the
    tight default tol.
    """
    mj, Mj = np.asarray(mj, float), np.asarray(Mj, float)
    mu, s2j, m_mean = component_scales(mj, Mj, delta)
    n = len(mj)
    f1 = f1_lowered_isothermal(g)
    from .df import h_michie
    hs = []
    for j in range(n):
        if h_for is not None:
            hs.append(h_for(j, s2j[j], mu[j]))
        elif ra is not None:
            hs.append(h_michie(ra * mu[j] ** eta * np.sqrt(s2j[j])))
        else:
            hs.append(h_isotropic())
    # raw component DFs in scaled energy; central density of each at psi = W0 (h = 1 at L = 0)
    raw = [(lambda E, s2=s2j[j]: f1(np.asarray(E, float) / s2)) for j in range(n)]
    rho_raw0 = np.array([rho_star(DF(raw[j], h_isotropic()), 1e-12, W0) for j in range(n)])
    alpha = Mj / Mj.sum()
    target = Mj / Mj.sum()
    rho0 = 9 / (4 * np.pi)
    hist = []
    kw_full = dict(kw)
    kw_coarse = dict(kw, dx=max(kw.get("dx", 0.01), 0.04), nv=40, neta=24)
    coarse = True
    for it in range(n_iter):
        c = alpha * rho0 / rho_raw0
        comps = [DF((lambda E, cj=c[j], fr=raw[j]: cj * fr(E)), hs[j]) for j in range(n)]
        cdf = CompositeDF(comps)
        m = solve_mode2(None, None, W0, normalise=False, _df=cdf, **(kw_coarse if coarse else kw_full))
        # component masses (every `stride`-th grid point during the iteration; full grid at the end)
        rho_j, mass_j = _component_profiles(comps, m, stride=6)
        frac = mass_j[:, -1] / mass_j[:, -1].sum()
        diff = float(np.mean((frac - target) ** 2))
        hist.append(diff)
        if verbose:
            print(f"  multimass iteration {it + 1}: mse = {diff:.3e}, r_t = {m.r_t:.4g}")
        if coarse and diff < tol_coarse:
            coarse = False          # switch to full resolution, re-evaluate before updating
            continue
        if not coarse and diff < tol:
            break
        alpha = alpha * (target / frac) ** 0.5
        alpha /= alpha.sum()
    rho_j, mass_j = _component_profiles(comps, m, stride=1)
    mm = MultiMassModel()
    mm.__dict__.update(m.__dict__)
    mm.df = cdf
    mm.comp_dfs = comps
    mm.mj, mm.Mj_target, mm.Mj = mj, Mj, mass_j[:, -1]
    mm.alpha, mm.mu, mm.s2j, mm.m_mean, mm.delta = alpha, mu, s2j, m_mean, delta
    mm.rho_j, mm.mass_j = rho_j, mass_j
    mm.iterations = hist
    return mm
