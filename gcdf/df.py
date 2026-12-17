"""Distribution functions f(E, L) = f1(E) * h(E, L)   (G = 1).

Energies. All factors are written in terms of eps = E_max - E >= 0, the binding energy
relative to the energy at which the DF is truncated. E_max = 0 for infinite models
(Hernquist, Plummer, so eps = |E|). For tidally truncated (King-type, "Mode II") models we
shift the potential so that Phi(r_t) = 0, so again E_max = 0 and eps = -E is King's
relative energy.

Energy parts f1(E):
  f1_lowered_isothermal(g)   LIMEPY family: g=0 Woolley, g=1 King, g=2 Wilson (sigma = 1)

Anisotropy factors h(E, L) (THEORY sections in brackets):
  h_isotropic()                       1
  h_const_beta(beta)                  L^(-2 beta)                                    [§6]
  h_beta_of_E(beta_fn)                L^(-2 beta(eps))  naive idea, diagnostic only    [§7.1-7.3]
  h_michie(ra)                        exp(-L^2 / (2 ra^2))   (sigma = 1)               [§8]
  h_cuddeford_louis(ra, alpha)        [1 + L^2/(2 ra^2 eps)]^(-alpha(eps))           [§7.4]
  h_two_radius(ra, alpha, r_in, beta_in)  CL with a central zone of anisotropy beta_in  [§23]
  h_circularity(A_fn, pot)            1 + A(eps) sin(2 pi c)/c * Tr(E,Lc)/Tr(E,cLc)  [§9]
  Osipkov-Merritt is not of product form: use DF_OM (f = f1(Q), Q = E + L^2/(2 ra^2)). [§8]

Profiles for the energy dependence of the anisotropy:
  alpha_step(alpha_in, alpha_out, eps_s, p)   smooth step in ln eps (THEORY §7.4)
  amplitude_profile(A0, eps_c, p)             A(eps) -> 0 at the centre (THEORY §9)

New families can be added by writing any vectorised h(E, L) (and/or f1); every solver
(Mode I inversion, Mode II self-consistent integration, moments, sampling) takes them as is.
"""
import numpy as np
from scipy.special import gammainc


class DF:
    """f(E, L) = f1(E) * h(E, L), zero for E >= E_max."""

    def __init__(self, f1, h, E_max=0.0, name=""):
        self.f1, self.h, self.E_max, self.name = f1, h, E_max, name
        # binding energy of a kink in f1 (black-hole cusp), used to split velocity integrals
        self.eps_break = getattr(f1, "eps_break", None)

    def __call__(self, E, L):
        """f(E, L) = f1(E) h(E, L), zero at and above the edge energy E_max."""
        E = np.asarray(E, float)
        Eb, Lb = np.broadcast_arrays(E, np.asarray(L, float))
        out = np.zeros(Eb.shape)
        ok = Eb < self.E_max
        if np.any(ok):
            out[ok] = self.f1(Eb[ok]) * self.h(Eb[ok], Lb[ok])
        return out


class DF_OM:
    """Osipkov-Merritt: f(E, L) = f1(Q), Q = E + L^2/(2 ra^2) (Binney 3.50)."""

    def __init__(self, f1, ra, E_max=0.0, name="Osipkov-Merritt"):
        self.f1, self.ra, self.E_max, self.name = f1, ra, E_max, name

    def __call__(self, E, L):
        """f(Q) with Q = E + L^2 / (2 ra^2), zero for Q >= E_max."""
        Q = np.asarray(E, float) + np.asarray(L, float) ** 2 / (2 * self.ra**2)
        out = np.zeros(np.shape(Q))
        ok = Q < self.E_max
        out[ok] = self.f1(Q[ok])
        return out


# ------------------------------------------------------------------ energy parts
def f1_lowered_isothermal(g=1.0, E_max=0.0, A=1.0):
    """Lowered isothermal energy part, sigma = 1 (Gieles & Zocchi 2015, eq 1):
    f1 = A * exp(eps) * P(g, eps) for g > 0 (P = regularised lower incomplete gamma),
    and A * exp(eps) (Woolley) for g = 0. g = 1: King, f1 = A (e^eps - 1)."""
    def f1(E):
        eps = np.clip(E_max - np.asarray(E, float), 0.0, None)
        if g == 0:
            return A * np.exp(eps) * (eps > 0)
        if g == 1:
            return A * np.expm1(eps)
        return A * np.exp(eps) * gammainc(g, eps)
    return f1


def f1_spes(B, eta):
    """SPES energy part (Claydon, Gieles, Varri, Heggie & Zocchi 2019, MNRAS, arXiv:1903.05954,
    eqs 3-4), sigma = 1, written with E = -eps (eps = Phi_t - Phi - v^2/2 = their E-hat):
        bound, E <= 0:              exp(eps) - B - C eps
        potential escapers, E > 0:  (1 - B) exp(eps / eta^2)
    with C = 1 - (1 - B)/eta^2, so that f and df/dE are continuous at E = 0.
    B = 1 gives C = 1, i.e. Wilson (g = 2: e^eps - 1 - eps), with no escapers (King, C = 0,
    is not in the family). 0 <= B <= 1, 0 < eta <= 1.
    The escaper branch never reaches zero: the model needs a cut-off energy E_cut > 0
    (DF with E_max = E_cut), set by solve_spes from a stop radius D r_crit."""
    C = 1.0 - (1.0 - B) / eta**2

    def f1(E):
        E = np.asarray(E, float)
        eps = -E
        bound = np.exp(np.minimum(eps, 700)) - B - C * eps
        esc = (1.0 - B) * np.exp(np.minimum(eps, 0.0) / eta**2)
        return np.where(E <= 0, np.maximum(bound, 0.0), esc)
    f1.B, f1.eta, f1.C = B, eta, C
    return f1


def f1_bh_cusp(f1, eps_b, p=0.25, E_max=0.0):
    """Energy part with a central black-hole cusp (THEORY §11.3, T.23):
         f(eps) = f1(eps)                      eps <= eps_b
         f(eps) = f1(eps_b) (eps/eps_b)^p      eps >  eps_b
    In the Kepler potential of the BH an isotropic f ~ eps^p gives rho ~ r^-(3/2 + p).
    p = 1/4 is the Bahcall-Wolf (1976) collisionally relaxed cusp, rho ~ r^-7/4;
    p = 0 gives rho ~ r^-3/2 (adiabatic growth into a core gives roughly this).
    The unmodified lowered isothermal f ~ e^eps cannot be used: around a point mass it
    gives rho ~ exp(GM/(r sigma^2)), an infinite mass.
    eps_b is normally the cluster's own central depth W0, so that only stars more bound
    than the bottom of the cluster potential (i.e. bound to the BH) are modified, and the
    model tends to the original one as M_bh -> 0. Applying it twice changes nothing."""
    fb = float(f1(np.array(E_max - eps_b)))

    def f(E):
        eps = E_max - np.asarray(E, float)
        inner = fb * np.power(np.maximum(eps, eps_b) / eps_b, p)
        # clamp before calling f1 so that exp(eps) never overflows deep in the BH well
        return np.where(eps > eps_b, inner, f1(np.maximum(E, E_max - eps_b)))
    f.eps_break = float(eps_b)
    return f


# ------------------------------------------------------------------ anisotropy factors
def h_isotropic():
    return lambda E, L: np.ones(np.broadcast(E, L).shape)


def h_const_beta(beta):
    return lambda E, L: np.power(np.maximum(L, 1e-300), -2.0 * beta) * np.ones_like(E)


def h_beta_of_E(beta_fn, E_max=0.0):
    """Naive energy-dependent beta (THEORY T.12): L^(-2 beta(eps)). Forces a central cusp
    rho ~ r^(-2 max beta) if beta > 0 anywhere (THEORY §7.3). Diagnostic only."""
    return lambda E, L: np.power(np.maximum(L, 1e-300), -2.0 * beta_fn(E_max - np.asarray(E)))


def h_michie(ra):
    """Michie / LIMEPY anisotropy, sigma = 1: exp(-L^2/(2 ra^2)) (Binney 3.49)."""
    return lambda E, L: np.exp(-(L * L) / (2 * ra * ra)) * np.ones_like(E)


def _as_fn(a):
    """Return a function of eps: `a` itself if callable, otherwise the constant a."""
    if callable(a):
        return a
    a0 = float(a)
    return lambda eps: np.full(np.shape(eps), a0)


def h_cuddeford_louis(ra, alpha, E_max=0.0):
    """beta(E)-Cuddeford-Louis factor (THEORY T.15 with L_a^2 = 2 ra^2 eps):
         [1 + L^2/(2 ra^2 eps)]^(-alpha(eps)),  eps = E_max - E.
    alpha constant -> classic Cuddeford-Louis (Binney 3.54). For truncated models eps is
    measured from the tidal energy, so k -> infinity at the edge (stars near the tidal
    radius are the most affected)."""
    afn = _as_fn(alpha)

    def h(E, L):
        eps = np.maximum(E_max - np.asarray(E, float), 1e-300)
        return np.power(1.0 + L * L / (2 * ra * ra * eps), -afn(eps))
    return h


def h_two_radius(ra, alpha, r_in=np.inf, beta_in=0.0, E_max=0.0, E_off=0.0):
    """Cuddeford-Louis factor with a separately adjustable central region (THEORY §23):

         h = [1 + x_in]^(-beta_in) * [1 + x_a]^(-(alpha - beta_in)),
         x_in = L^2 / (2 r_in^2 (eps + E_off)),   x_a = L^2 / (2 ra^2 (eps + E_off)),   eps = E_max - E.

    With r_in < ra the anisotropy has three zones:
        r << r_in          isotropic (needed in a flat core: f = L^(-2 beta) g(E) forces rho ~ r^(-2 beta));
        r_in << r << ra    beta ~ beta_in   (the central anisotropy that can mimic or hide a black hole);
        r >> ra            beta ~ alpha     (the outer anisotropy, as in plain Cuddeford-Louis).
    r_in = inf or beta_in = 0 gives back h_cuddeford_louis(ra, alpha). r_in -> 0 gives Cuddeford's (1991)
    L^(-2 beta_in) form at the centre, which is allowed only inside a cusp (An & Evans 2006: gamma >= 2 beta_0)."""
    if not (np.isfinite(r_in) and beta_in != 0):
        beta_in = 0.0  # no central zone

    def h(E, L):
        e = np.maximum(E_max - np.asarray(E, float), 0.0) + E_off
        e = np.maximum(e, 1e-300)
        out = np.power(1.0 + L * L / (2 * ra * ra * e), -(alpha - beta_in)) if np.isfinite(ra) else 1.0
        if np.isfinite(r_in) and beta_in != 0:
            out = out * np.power(1.0 + L * L / (2 * r_in * r_in * e), -beta_in)
        return out
    return h


def alpha_step(alpha_in, alpha_out, eps_s, p=2.0):
    """Smooth step in ln eps: alpha -> alpha_in for eps >> eps_s (deeply bound, centre),
    alpha -> alpha_out for eps << eps_s (loosely bound, outskirts)."""
    def a(eps):
        x = np.power(np.maximum(eps, 1e-300) / eps_s, p)
        return alpha_out + (alpha_in - alpha_out) * x / (1 + x)
    return a


def amplitude_profile(A0, eps_c, p=1.0):
    """A(eps) = A0 * (1 - eps/eps_c)^p for eps < eps_c, else 0. eps_c = central binding
    energy, so A -> 0 at the centre (central isotropy, Binney p. 139)."""
    def A(eps):
        x = np.clip(1 - np.asarray(eps) / eps_c, 0, 1)
        return A0 * x**p
    return A


def h_circularity(A_fn, pot, E_max=0.0, nE=160, nc=41):
    """Circularity factor 1 + h(c) (Binney 3.67, THEORY T.19):
        h(c) = A(eps) * sin(2 pi c)/c * Tr(E, Lc) / Tr(E, c Lc),  c = L / Lc(E).
    The period ratio is tabulated on an (E, c) grid for the given potential `pot`
    (SphericalPotential). A_fn takes eps = E_max - E.
    Positivity: 1 + h >= 0 needs roughly -1/(2 pi) <= A <= 1/1.37 (sinc ranges over
    [-1.37, 2pi]); check with `positivity`."""
    from scipy.interpolate import RegularGridInterpolator
    # Grid uniform in ln(eps): from 1e-3 of the binding energy at the half-mass radius up to
    # the bottom of the potential. This covers both the cluster and, if present, the deep
    # 1/r well of a central black hole (where a linear grid in E would put all of the
    # cluster's energies into one cell).
    eps_top = E_max - float(pot.phi(pot.r[0]))
    r_half = float(np.interp(0.5 * pot.mass_grid[-1], pot.mass_grid, pot.r))
    eps_bot = 1e-3 * min(E_max - float(pot.phi(r_half)), eps_top)
    Egrid = np.sort(E_max - np.geomspace(eps_bot, 0.998 * eps_top, nE))
    cgrid = np.linspace(0.0, 1.0, nc)
    Lc = pot.Lc_of_E(Egrid)
    EE = np.repeat(Egrid[:, None], nc, 1)
    LL = Lc[:, None] * np.maximum(cgrid, 1e-6)[None, :] * (1 - 1e-6)
    T = pot.Tr_vec(EE, LL)
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = T[:, -1:] / T                   # Tr(E, Lc) / Tr(E, c Lc)
    # The most bound rows can be unresolved (orbits smaller than the innermost grid cell, only
    # with a central BH). They lie deep in the Kepler regime, where T_r is independent of L
    # and the ratio is exactly 1; copy the deepest well-resolved row into them.
    good = np.all(np.isfinite(ratio) & (ratio > 0), axis=1)
    if not good.all():
        first_good = int(np.argmax(good))       # Egrid ascending: index 0 = most bound
        ratio[:first_good] = ratio[first_good]
        ratio[~good] = 1.0                      # any isolated bad rows elsewhere
    lgrid = np.log(E_max - Egrid)[::-1]          # ln eps, increasing
    interp = RegularGridInterpolator((lgrid, cgrid), ratio[::-1], bounds_error=False, fill_value=None)

    def h(E, L):
        E = np.asarray(E, float)
        Ec = np.clip(E, Egrid[0], Egrid[-1])
        c = np.clip(L / pot.Lc_of_E(Ec), 0, 1)
        sinc = np.where(c > 1e-8, np.sin(2 * np.pi * c) / np.maximum(c, 1e-8), 2 * np.pi)
        return 1.0 + A_fn(E_max - E) * sinc * interp(np.stack([np.log(E_max - Ec), c], -1))
    h.ratio_table = (Egrid, cgrid, ratio)
    return h
