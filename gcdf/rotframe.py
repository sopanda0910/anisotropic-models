"""Rotating-frame DFs f(E_J, L) and an exact Monte Carlo sampler for any f(E, L, L_z)
(THEORY §15). Additive module: nothing in the existing gcdf modules is changed.

Rotating-frame family
---------------------
Take any non-rotating DF f0(E, L) = f1(E) h0(E, L) and evaluate it at the Jacobi-like energy
E_J = E - u, where u = Omega L_z is the energy shift of a frame rotating at angular speed Omega:

    f(E, L, L_z) = f1(E_J) h0(E_J, L)   for E < E_max and E_J < E_max, else 0.

The shift u may depend on the integrals (`shift_*` helpers):
    shift_rigid(Omega)               u = Omega L_z                (rigid rotation, Wilson 1975)
    shift_differential(Omega, L1)    u = Omega L_z/(1+(L_z/L1)^2) (Varri & Bertin 2012, c = 1)
    shift_energy(Omega0, W0, p)      u = Omega0 (eps/W0)^p L_z    (Omega(E): bound stars spin faster)
f depends only on integrals of the spherical potential, so Jeans' theorem holds; it is a
reparametrisation inside f(E, L, L_z), selected by the physical picture "a non-rotating DF seen
from a rotating frame". The spherical (monopole) potential is solved from the orientation
average f_even(E, L) = (1/2) int f(E, L, L mu) d mu, tabulated by `orientation_average_h`.
The flattened density and all moments follow from the full f (gcdf.axisym).

Sampler (`sample_full`)
-----------------------
For f(E, L, L_z) in the spherical potential of its orientation average f_even:
  1. draw (x, v) from f_even (gcdf.sample.sample, rotation axis +z): a spherical, orientation-
     isotropic sample;
  2. flattening: keep each star with probability w / w_max, w = f_sym(E, L, |L_z|) / f_even(E, L),
     f_sym = [f(+|L_z|) + f(-|L_z|)]/2 (the even-in-L_z part). The kept stars follow f_sym exactly;
     w = 1 identically when the even part is spherical (kappa-tanh family), and then nothing is
     rejected;
  3. sign of L_z: set L_z > 0 with probability f(E, L, +|L_z|) / [2 f_sym], by reversing v_phi
     (a measure-preserving map that keeps E, L and |L_z|). The result follows f exactly.
Step 2 is what the shortcut "sample f_even and then assign the sign" misses for the rigid /
differential / rotating-frame families, whose even part depends on L_z^2 (they are flattened).
"""
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .df import DF
from .rotation import GeneralRotatingDF
from .selfconsistent import solve_mode2
from .sample import sample


# ------------------------------------------------------------------ shifts u(E, L, Lz)
def shift_rigid(Omega):
    return lambda E, L, Lz: Omega * np.asarray(Lz, float)


def shift_differential(Omega, L1):
    return lambda E, L, Lz: Omega * np.asarray(Lz, float) / (1 + (np.asarray(Lz, float) / L1) ** 2)


def shift_energy(Omega0, W0, p=1.0, E_max=0.0):
    """u = Omega(eps) Lz with Omega = Omega0 (eps/W0)^p, eps = E_max - E (inertial binding
    energy): the most bound stars rotate fastest, loosely bound (fast-moving) stars barely."""
    def u(E, L, Lz):
        eps = np.clip(E_max - np.asarray(E, float), 0.0, None)
        return Omega0 * (eps / W0) ** p * np.asarray(Lz, float)
    return u


def rotframe_full(f1, h0, shift, E_max=0.0):
    """f(E, L, Lz) = f1(E_J) h0(E_J, L) for E < E_max and E_J = E - u < E_max (else 0)."""
    def f(E, L, Lz):
        E = np.asarray(E, float)
        EJ = E - shift(E, L, Lz)
        ok = (E < E_max) & (EJ < E_max)
        EJc = np.minimum(EJ, E_max)
        out = f1(EJc) * h0(EJc, np.broadcast_to(L, EJc.shape))
        return np.where(ok, out, 0.0)
    return f


# ------------------------------------------------------------------ orientation average
def orientation_average_h(f_full, f1, eps_max, n_mu=64, n_eps=160, n_L=160, L_range=(1e-4, 1e4), E_max=0.0):
    """h(E, L) = f_even(E, L) / f1(E), f_even = (1/2) int_{-1}^{1} f_full(E, L, L mu) d mu,
    tabulated on (ln eps, ln L) (Gauss-Legendre in mu) and interpolated bilinearly in log h.
    Any overall normalisation of f_full and f1 cancels if both use the same f1."""
    mu, wmu = np.polynomial.legendre.leggauss(n_mu)
    le = np.linspace(np.log(1e-5), np.log(eps_max * 1.05), n_eps)
    lL = np.linspace(np.log(L_range[0]), np.log(L_range[1]), n_L)
    E = (E_max - np.exp(le))[:, None, None]
    L = np.exp(lL)[None, :, None]
    shp = (n_eps, n_L, n_mu)
    f = f_full(np.broadcast_to(E, shp), np.broadcast_to(L, shp), np.broadcast_to(L * mu[None, None, :], shp))
    avg = 0.5 * np.sum(wmu * f, -1)
    table = avg / np.maximum(f1(E[:, :, 0]), 1e-300)
    interp = RegularGridInterpolator((le, lL), np.log(np.maximum(table, 1e-300)), bounds_error=False, fill_value=None)

    def h(Ein, Lin):
        e = np.clip(np.log(np.maximum(E_max - np.asarray(Ein, float), 1e-300)), le[0], le[-1])
        l = np.clip(np.log(np.maximum(np.asarray(Lin, float), L_range[0])), lL[0], lL[-1])
        e, l = np.broadcast_arrays(e, l)
        return np.exp(interp(np.stack([e, l], -1)))
    h.table = (le, lL, table)
    return h


def solve_rotframe(f1, h0, shift, W0, **kw):
    """Mode II model of the rotating-frame DF f1(E_J) h0(E_J, L): the spherical potential is
    solved from the orientation average. Returns (model, GeneralRotatingDF with the full f).
    f1 is the raw (unnormalised) energy part; solve_mode2 rescales it so that r0 = 1, and the
    full f is rebuilt from the model's rescaled f1."""
    h = orientation_average_h(rotframe_full(f1, h0, shift), f1, W0)
    m = solve_mode2(f1, h, W0, **kw)
    rdf = GeneralRotatingDF(rotframe_full(m.df.f1, h0, shift), m.df)
    return m, rdf


# ------------------------------------------------------------------ sampler
def _flip_sign(pos, vel, flip):
    """Reverse the azimuthal velocity (about +z) of the flagged stars: keeps E, L, |Lz|."""
    R = np.hypot(pos[:, 0], pos[:, 1])
    ephi = np.stack([-pos[:, 1], pos[:, 0], np.zeros(len(R))], -1) / np.maximum(R, 1e-300)[:, None]
    vphi = np.sum(vel * ephi, 1)
    vel = vel.copy()
    vel[flip] -= 2 * vphi[flip, None] * ephi[flip]
    return vel


def sample_full(f_full, model, N, seed=None, r_max=None, batch=None, return_info=False):
    """Exact Monte Carlo sample of f_full(E, L, Lz) (rotation axis +z) in the spherical potential
    of model (whose model.df is the orientation average of f_full). See module docstring.
    Returns dict x, y, z, vx, vy, vz (and the acceptance info if return_info)."""
    rng = np.random.default_rng(seed)
    r_max = r_max or 0.999 * model.r_t
    out = {k: [] for k in ("x", "y", "z", "vx", "vy", "vz")}
    n_have, acc_hist, wmax_hist = 0, [], []
    batch = min(batch or int(1.2 * N), 3_000_000)
    while n_have < N:
        s = sample(model.df, model.pot, batch, r_max, seed=int(rng.integers(2**31)))
        pos = np.stack([s["x"], s["y"], s["z"]], -1)
        vel = np.stack([s["vx"], s["vy"], s["vz"]], -1)
        r = np.linalg.norm(pos, axis=1)
        E = 0.5 * np.sum(vel**2, 1) + model.pot.phi(r)
        Lvec = np.cross(pos, vel)
        L = np.linalg.norm(Lvec, axis=1)
        aLz = np.abs(Lvec[:, 2])
        fp, fm = f_full(E, L, aLz), f_full(E, L, -aLz)
        fe = model.df(E, L)
        fsym = 0.5 * (fp + fm)
        w = fsym / np.maximum(fe, 1e-300)
        w_max = max(float(w.max()), 1.0)
        keep = rng.random(batch) * w_max < w
        p_plus = fp / np.maximum(fp + fm, 1e-300)
        want_plus = rng.random(batch) < p_plus
        is_plus = Lvec[:, 2] > 0
        vel = _flip_sign(pos, vel, want_plus != is_plus)
        acc_hist.append(keep.mean()); wmax_hist.append(w_max)
        for k, a in zip(("x", "y", "z"), pos[keep].T):
            out[k].append(a)
        for k, a in zip(("vx", "vy", "vz"), vel[keep].T):
            out[k].append(a)
        n_have += int(keep.sum())
        batch = min(int(1.1 * (N - n_have) / max(keep.mean(), 1e-3)) + 1000, 3_000_000)
    res = {k: np.concatenate(v)[:N] for k, v in out.items()}
    if return_info:
        res["info"] = dict(acceptance=float(np.mean(acc_hist)), w_max=float(max(wmax_hist)))
    return res


def incline(s, incl_deg):
    """Rotate a sample (rotation axis +z) so that the axis lies in the y-z plane at incl_deg
    from the line of sight z (z away from the observer; the gcdf.axisym convention): axis ->
    (0, sin i, cos i). Sky = (x, y), v_los = vz."""
    i = np.radians(incl_deg)
    c, sn = np.cos(i), np.sin(i)
    # rotation about x by -i: (x, y, z) -> (x, c y + s z, -s y + c z)
    o = {"x": s["x"], "vx": s["vx"]}
    o["y"] = c * s["y"] + sn * s["z"]; o["z"] = -sn * s["y"] + c * s["z"]
    o["vy"] = c * s["vy"] + sn * s["vz"]; o["vz"] = -sn * s["vy"] + c * s["vz"]
    return o
