"""Which rotating DF families reproduce the SKEWED tangential proper-motion distribution of
rotating globular clusters (47 Tuc: h3(v_T) * sign<v_T> ~ -0.2 at 1.5-8 r_h, excess kurtosis
kappa_T ~ +0.15, kappa_R ~ -0.35)? A model-capability check (THEORY §15), not a fit: each
family's rotation amplitude is scaled once so that <v_T>/sigma_R at 1.8-5.5 R_h and i = 35 deg
matches 47 Tuc; everything else is a prediction.

Measurement (same estimators as scripts/gaia_qualitative.py, no errors): exact Monte Carlo
samples of the full f(E, L, Lz) (gcdf.rotframe.sample_full), inclined by i (rotation axis i from
the line of sight), split into rings in R / R_h (R_h = projected half-mass radius of the sample);
inside each ring the PMs are rescaled to the ring's median radius exactly as the data were
(sigma and <v_T> gradients removed), then
  * Gram-Charlier ML (mean, sigma, h3, h4) of v_R and v_T  -> h3 (the data's skewness estimator)
  * generalized-Gaussian ML                                  -> excess kurtosis (the data's kappa)
  * moment skewness / kurtosis, <v_T>/sigma_R, sigma_T/sigma_R (about the mean).
Exact projected moments (gcdf.observe.ShapeCurves) give <v_T>/sigma_R, the LOS rotation amplitude
A/s_rot and the isophotal ellipticity.

Usage (from the project root):
  PYTHONPATH=. .venv/Scripts/python scripts/rotation_skew_check.py validate
  PYTHONPATH=. .venv/Scripts/python scripts/rotation_skew_check.py run [model-key ...]
  PYTHONPATH=. .venv/Scripts/python scripts/rotation_skew_check.py figs
Outputs: figures/rotation_skew/{model_curves.csv, calibration.csv, validation.txt, *.png}.
"""
import json
import os
import sys
import time
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import optimize  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
warnings.filterwarnings("ignore")

from gcdf.df import f1_lowered_isothermal, h_isotropic, h_michie, h_cuddeford_louis, alpha_step, DF  # noqa: E402
from gcdf.selfconsistent import solve_mode2  # noqa: E402
from gcdf.rotation import (RotatingDF, GeneralRotatingDF, h_rigid_rotator_king, rigid_rotator_king,  # noqa: E402
                           u_differential, h_orientation_average, differential_rotator_king)
from gcdf.rotframe import (solve_rotframe, shift_rigid, shift_energy, shift_differential,  # noqa: E402
                           sample_full, incline, orientation_average_h, rotframe_full)
from gcdf.multimass import solve_multimass  # noqa: E402
from gcdf.observe import ShapeCurves  # noqa: E402
from gaia_qualitative import _gc_logpdf, _gg_logpdf_conv, gg_kurt, SQ24  # noqa: E402

OUT = os.path.join(ROOT, "figures", "rotation_skew")
os.makedirs(OUT, exist_ok=True)
F1K = f1_lowered_isothermal(1)
W0 = 8.5
INCLS = (0.0, 35.0, 90.0)
N_STARS = int(os.environ.get("RSK_N", 2_000_000))
N_FIT = int(os.environ.get("RSK_NFIT", 60_000))
# 47 Tuc, Gaia DR4 (figures/gaia_qual/NGC104_shape.csv): <v_T>/sigma_R in the rings at 1.8-5.5 r_h
CAL_R = np.array([1.796, 2.329, 2.884, 3.523, 4.338, 5.546])
CAL_V = np.array([0.729, 0.665, 0.666, 0.655, 0.678, 0.599])
CAL_INCL = 35.0


def proj_rh(model):
    """Projected half-mass radius of the (spherical) even part, from rho(r) on the model grid:
    M_proj(<R) = M_tot - int_R^rt 4 pi r^2 rho sqrt(1 - R^2/r^2) dr."""
    r, rho = np.asarray(model.r), np.asarray(model.rho)
    ok = (r <= model.r_t) & (rho > 0)
    r, rho = r[ok], rho[ok]
    w = 4 * np.pi * r ** 3 * rho                     # dM/dln r
    lr = np.log(r)
    Mtot = np.trapezoid(w, lr)
    R = np.geomspace(r[1], r[-1] * 0.999, 300)
    Mp = np.array([Mtot - np.trapezoid(np.where(r > Rk, w * np.sqrt(np.clip(1 - (Rk / r) ** 2, 0, 1)), 0), lr) for Rk in R])
    return float(np.exp(np.interp(0.5 * Mtot, Mp, np.log(R))))


# ===================================================================== model families
_KING = {}


def king(W):
    """(King model of central potential W, its projected half-mass radius), solved once and remembered."""
    if W not in _KING:
        m = solve_mode2(F1K, h_isotropic(), W)
        _KING[W] = (m, proj_rh(m))
    return _KING[W]


def mk_tanh(lam, W=W0):
    """Family 1: King + kappa tanh(Lz/L0), L0 = lam * R_h * sigma. amp = kappa (linear)."""
    m, rh = king(W)

    def build(kappa):
        """Model with rotation amplitude kappa (at most 1)."""
        rot = RotatingDF(m.df, min(kappa, 1.0), L0=lam * rh)
        return m, rot, rot
    return build


def mk_rigid():
    """Family 2: rigid rotator f_King(eps + omega Lz) (existing gcdf.rotation)."""
    def build(om):
        """Model rotating rigidly at angular speed om."""
        m = solve_mode2(F1K, h_rigid_rotator_king(om), W0)
        rot = rigid_rotator_king(m, om)
        return m, rot, rot.f_full
    return build


def mk_diff(lam):
    """Family 3: differential rotator f_King(eps + u(Lz)), u = om Lz/(1+(Lz/L1)^2), L1 = lam R_h(King)."""
    _, rhK = king(W0)
    L1 = lam * rhK

    def build(umax):
        """Model whose rotation term u(Lz) peaks at umax."""
        u = u_differential(2 * umax / L1, L1)
        m = solve_mode2(F1K, h_orientation_average(u, W0), W0)
        rot = differential_rotator_king(m, u)
        return m, rot, rot.f_full
    return build


def mk_rotframe(h0, shift_of_amp):
    """Family 4: rotating-frame f1(E_J) h0(E_J, L), E_J = E - u(E, L, Lz)."""
    def build(amp):
        """Self-consistent model with rotation amplitude amp."""
        m, rot = solve_rotframe(F1K, h0, shift_of_amp(amp), W0)
        return m, rot, rot.f_full
    return build


def mk_twocomp(frac, mass_ratio, kind, lam_odd=0.01):
    """Family 5: hot non-rotating King + cold rotating minority (mass fraction frac, temperature
    ratio T_c/T_h = 1/mass_ratio via the multi-mass s_j^2 scaling, delta = 1/2).
    kind 'rigid': cold component f_King((eps + omega Lz)/s_c^2) (amp = omega);
    kind 'odd':   cold component f_King(eps/s_c^2) [1 + kappa tanh(Lz/L0)], L0 = lam_odd R_h (amp = kappa)."""
    mj = np.array([1.0, mass_ratio])
    Mj = np.array([1 - frac, frac])
    _, rhK = king(W0)
    cache = {}

    def solve(om):
        """Solve the two-component model; the odd kind does not change the density, so it is solved once."""
        key = round(om, 8) if kind == "rigid" else 0.0
        if key not in cache:
            def h_for(j, s2, mu, om=om):
                """Angular-momentum factor of component j: the cold one (j = 1) rotates if the kind is rigid."""
                if j == 1 and kind == "rigid":
                    hr = h_rigid_rotator_king(om / s2)
                    return lambda E, L: hr(np.asarray(E, float) / s2, L)
                return h_isotropic()
            cache[key] = solve_multimass(mj, Mj, W0, h_for=h_for, tol=1e-7)
        return cache[key]

    def build(amp):
        """Two-component model with the cold component's rotation amplitude amp."""
        mm = solve(amp if kind == "rigid" else 0.0)
        hot, cold = mm.comp_dfs
        s2c = mm.s2j[1]
        if kind == "rigid":
            om = amp

            def f_full(E, L, Lz):
                E = np.asarray(E, float)
                EJ = np.minimum(E - om * np.asarray(Lz, float), 0.0)
                fc = np.where((E < 0) & (E - om * np.asarray(Lz, float) < 0), cold.f1(EJ), 0.0)
                return hot(E, L) + fc
        else:
            kap = min(amp, 1.0)
            L0 = lam_odd * rhK

            def f_full(E, L, Lz):
                return hot(E, L) + cold(E, L) * kap * np.tanh(np.asarray(Lz, float) / L0) + cold(E, L)
        rot = GeneralRotatingDF(f_full, mm.df)
        mm.s2c = s2c
        return mm, rot, f_full
    return build


def specs():
    """key -> (family, label, builder, amplitude kind, amplitude bracket / fixed value)."""
    rhK = king(W0)[1]
    S = {}
    for lam in (0.01, 0.1, 0.3, 1.0, 3.0):
        S[f"tanh_L{lam:g}"] = ("1 King+tanh", f"L0={lam:g} R_h sigma", mk_tanh(lam), "linear", None)
    # the GAIA_QUALITATIVE reference: W0 = 7, kappa = 0.9, L0 = 0.5 r_half(3D)
    m7, rh7 = king(7.0)
    S["ref_W7"] = ("0 doc reference", "W0=7 kappa=0.9 L0=0.5 r_half", mk_tanh(0.5 * m7.r_half / rh7, 7.0), "fixed", 0.9)
    S["rigid"] = ("2 rigid", "f_K(eps+omega Lz)", mk_rigid(), "log", (0.003, 0.3))
    for lam in (0.3, 1.0):
        S[f"diff_L{lam:g}"] = ("3 differential", f"L1={lam:g} R_h sigma", mk_diff(lam), "log", (0.05, 8.0))
    S["rf_michie"] = ("4 rot. frame", "Michie r_a=20 r0, rigid Omega",
                      mk_rotframe(h_michie(20.0), shift_rigid), "log", (0.003, 0.3))
    S["rf_tang"] = ("4 rot. frame", "tangential CL(E_J), rigid Omega",
                    mk_rotframe(h_cuddeford_louis(3.0, alpha_step(0.0, -0.5, 1.0)), shift_rigid), "log", (0.003, 0.3))
    for p in (1.0, 1.5, 1.75, 2.0):
        S[f"rf_OmE_p{p:g}"] = ("4 rot. frame", f"Omega(eps)=Omega0 (eps/W0)^{p:g}, King",
                               mk_rotframe(h_isotropic(), lambda a, p=p: shift_energy(a, W0, p)), "log", (0.003, 100.0))
    S["rf_OmE_p2_michie"] = ("4 rot. frame", "Omega(eps) p=2, Michie r_a=20 r0",
                             mk_rotframe(h_michie(20.0), lambda a: shift_energy(a, W0, 2.0)), "log", (0.003, 100.0))
    S["rf_diff_michie"] = ("4 rot. frame", "Omega(Lz) (L1=0.3 R_h), Michie r_a=20 r0",
                           mk_rotframe(h_michie(20.0), lambda a: shift_differential(a, 0.3 * rhK)), "log", (0.01, 3.0))
    for frac in (0.2, 0.4):
        S[f"two_rigid_f{frac:g}"] = ("5 two-component", f"cold rigid, f={frac:g}, T_c/T_h=0.5",
                                     mk_twocomp(frac, 2.0, "rigid"), "log", (0.003, 0.5))
        S[f"two_odd_f{frac:g}"] = ("5 two-component", f"cold all-prograde, f={frac:g}, T_c/T_h=0.5",
                                   mk_twocomp(frac, 2.0, "odd"), "linear", None)
    S["two_odd_f0.4_T0.7"] = ("5 two-component", "cold all-prograde, f=0.4, T_c/T_h=0.7",
                              mk_twocomp(0.4, 1 / 0.7, "odd"), "linear", None)
    S["two_rigid_f0.4_T0.7"] = ("5 two-component", "cold rigid, f=0.4, T_c/T_h=0.7",
                                mk_twocomp(0.4, 1 / 0.7, "rigid"), "log", (0.003, 0.5))
    S["two_odd_f0.2_T0.25"] = ("5 two-component", "cold all-prograde, f=0.2, T_c/T_h=0.25",
                               mk_twocomp(0.2, 4.0, "odd"), "linear", None)
    return S


# ===================================================================== calibration
def vt_curve(model, rot, rh, incl=CAL_INCL, R_rh=CAL_R):
    """|<v_T>| / sigma_R of the model at the radii R_rh (in units of rh), seen at inclination incl."""
    sc = ShapeCurves(model, rot, incl, R=R_rh * rh)
    return np.abs(sc.vT) / sc.sig_R


def calibrate(key, spec):
    """Choose the rotation amplitude of one model so that it matches 47 Tuc's <v_T>/sigma_R.

    "fixed": given; "linear": <v_T> is proportional to it (least squares, capped at 1); "log": bounded
    search in its logarithm. Returns amplitude, model, rotation, full f, R_h and the resulting curve.
    """
    fam, lab, build, kind, br = spec
    t = time.time()
    if kind == "fixed":
        amp = br
    elif kind == "linear":
        m, rot, _ = build(1.0)
        rh = proj_rh(m)
        v1 = vt_curve(m, rot, rh)
        amp = float(np.sum(v1 * CAL_V) / np.sum(v1 * v1))
        if amp > 1:
            print(f"  {key}: kappa needed = {amp:.2f} > 1, capped at 1", flush=True)
            amp = 1.0
    else:
        def cost(la):
            """Squared distance from 47 Tuc's rotation curve at amplitude exp(la); 1000 if the model fails."""
            try:
                m, rot, _ = build(np.exp(la))
                if not m.truncated:
                    return 1e3
                v = vt_curve(m, rot, proj_rh(m))
            except Exception as e:  # noqa: BLE001
                print("   cal failure", key, np.exp(la), e)
                return 1e3
            return float(np.sum((v - CAL_V) ** 2))
        r = optimize.minimize_scalar(cost, bounds=np.log(br), method="bounded", options=dict(xatol=0.02))
        amp = float(np.exp(r.x))
    m, rot, f_full = build(amp)
    rh = proj_rh(m)
    v = vt_curve(m, rot, rh)
    print(f"  {key}: amp={amp:.4g}  <vT>/sigR(35deg) at {CAL_R.round(1)} = {v.round(2)}  ({time.time() - t:.0f}s)", flush=True)
    return amp, m, rot, f_full, rh, v


# ===================================================================== measurement
def _gc_fit(v):
    """(h3, excess kurtosis) of the velocities v from a Gram-Charlier maximum-likelihood fit."""
    mu, sd = v.mean(), v.std()

    def nll(t):
        """-ln L of mean, ln sigma, h3, h4."""
        if np.any(np.abs(t[2:]) > 0.6):
            return 1e30
        return -np.sum(_gc_logpdf(v, t[0], np.exp(t[1]), 0.0, t[2], t[3]))
    r = optimize.minimize(nll, [mu, np.log(sd), 0, 0], method="Nelder-Mead",
                          options=dict(maxiter=3000, xatol=1e-6, fatol=1e-6))
    return r.x[2], SQ24 * r.x[3]


def _gg_fit(v):
    """Excess kurtosis of v from a generalized-Gaussian maximum-likelihood fit."""
    mu, sd = v.mean(), v.std()
    z = np.zeros_like(v)

    def nll(t):
        """-ln L of mean, ln scale, ln shape exponent."""
        b = np.exp(t[2])
        if not 0.6 < b < 12:
            return 1e30
        return -np.sum(_gg_logpdf_conv(v, t[0], np.exp(t[1]), b, z))
    r = optimize.minimize(nll, [mu, np.log(sd), np.log(2.0)], method="Nelder-Mead",
                          options=dict(maxiter=2000, xatol=1e-5, fatol=1e-5))
    return gg_kurt(np.exp(r.x[2]))


def _smooth_profiles(R, vR, vT):
    """Fine-binned sigma_1D(R) = sqrt((sR^2+sT^2)/2) and <v_T>(R), interpolated in log R
    (the data use the pipeline's binned profiles the same way)."""
    e = np.quantile(R, np.linspace(0, 1, 81))
    idx = np.clip(np.searchsorted(e, R) - 1, 0, 79)
    Rm = np.array([np.median(R[idx == k]) for k in range(80)])
    mT = np.array([vT[idx == k].mean() for k in range(80)])
    s1 = np.array([np.sqrt(0.5 * (vR[idx == k].var() + vT[idx == k].var())) for k in range(80)])
    lr = np.log(Rm)
    return (lambda x: np.exp(np.interp(np.log(x), lr, np.log(s1)))), (lambda x: np.interp(np.log(x), lr, mT))


def measure(s, incl, rng, edges_rh=np.geomspace(0.5, 10.0, 12), fits=True):
    """Observe the star sample s at inclination incl and measure it as the Gaia data were measured.

    One row per ring (edges in units of the projected half-mass radius): <v_T>/sigma_R, sigma_T/sigma_R,
    skewness, kurtosis and, with fits=True, the maximum-likelihood h3 and kurtosis. Skewness is signed
    so that negative means a tail against the rotation.
    """
    o = incline(s, incl)
    x, y = o["x"], o["y"]
    R = np.hypot(x, y)
    rh = float(np.median(R))
    vR = (x * o["vx"] + y * o["vy"]) / R
    vT = (x * o["vy"] - y * o["vx"]) / R
    vl = o["vz"]
    pa = np.arctan2(y, x)
    sigf, vtf = _smooth_profiles(R, vR, vT)
    rows = []
    for r0, r1 in zip(edges_rh[:-1] * rh, edges_rh[1:] * rh):
        sel = np.where((R >= r0) & (R < r1))[0]
        if sel.size < 3000:
            continue
        Rm = float(np.median(R[sel]))
        f = sigf(Rm) / sigf(R[sel])
        uR = f * vR[sel]
        uT = f * (vT[sel] - vtf(R[sel])) + vtf(Rm)
        mT = uT.mean()
        sgn = np.sign(mT) if abs(mT) > 1e-9 else 1.0
        row = dict(incl=incl, R_rh=Rm / rh, n=int(sel.size), rh=rh, vT_sR=abs(mT) / uR.std(),
                   sT_sR=uT.std() / uR.std(), sgn=sgn)
        for c, u in (("R", uR), ("T", uT)):
            d = u - u.mean()
            m2 = np.mean(d * d)
            row[f"skew{c}"] = np.mean(d ** 3) / m2 ** 1.5 * (sgn if c == "T" else 1)
            row[f"kmom{c}"] = np.mean(d ** 4) / m2 ** 2 - 3
        # LOS rotation from the stars: v_los = a + b sin PA + c cos PA
        M = np.stack([np.ones(sel.size), np.sin(pa[sel]), np.cos(pa[sel])], -1)
        co = np.linalg.lstsq(M, vl[sel], rcond=None)[0]
        row["A_los_mc"] = float(np.hypot(co[1], co[2])) / uR.std()
        if fits:
            sub = rng.choice(sel.size, min(sel.size, N_FIT), replace=False)
            for c, u in (("R", uR[sub]), ("T", uT[sub])):
                h3, kgc = _gc_fit(u)
                row[f"h3{c}"] = h3 * (sgn if c == "T" else 1)
                row[f"kgc{c}"] = kgc
                row[f"kgg{c}"] = _gg_fit(u)
            row["e_h3"] = float(np.sqrt(6.0 / len(sub)))     # ~ statistical error of h3
        rows.append(row)
    return pd.DataFrame(rows)


def exact_curves(m, rot, rh, incl):
    """The same profiles from the projected moments of the model: no sampling noise, for comparison."""
    R = np.geomspace(0.3, 12, 30) * rh
    R = R[R < 0.95 * m.r_t]
    sc = ShapeCurves(m, rot, incl, R=R, method="axisym")
    return pd.DataFrame(dict(incl=incl, R_rh=R / rh, vT_sR=np.abs(sc.vT) / sc.sig_R, sT_sR=sc.sig_T / sc.sig_R,
                             A_srot=sc.A_los / np.maximum(sc.s_rot, 1e-9), eps=sc.eps,
                             tot_sR=np.sqrt(sc.sig_T ** 2 + sc.vT ** 2) / sc.sig_R))


def run(keys=None):
    """Calibrate, sample and measure the models named in keys (default: all); one csv per model in runs/."""
    S = specs()
    keys = keys or list(S)
    for key in keys:
        fam, lab, *_ = S[key]
        fcsv = os.path.join(OUT, "runs", f"{key}.csv")
        os.makedirs(os.path.dirname(fcsv), exist_ok=True)
        print(f"== {key}: {fam} / {lab}", flush=True)
        t = time.time()
        amp, m, rot, f_full, rh, vcal = calibrate(key, S[key])
        s = sample_full(f_full, m, N_STARS, seed=11, return_info=True)
        info = s.pop("info")
        rng = np.random.default_rng(5)
        parts = []
        for inc in INCLS:
            d = measure(s, inc, rng, fits=(inc != 90.0))
            oi = incline(s, inc)
            ex = exact_curves(m, rot, float(np.median(np.hypot(oi["x"], oi["y"]))), inc)
            for col in ("A_srot", "eps", "tot_sR"):
                d[col] = np.interp(np.log(d.R_rh), np.log(ex.R_rh), ex[col])
            d["vT_sR_exact"] = np.interp(np.log(d.R_rh), np.log(ex.R_rh), ex.vT_sR)
            d["sT_sR_exact"] = np.interp(np.log(d.R_rh), np.log(ex.R_rh), ex.sT_sR)
            parts.append(d)
            ex.assign(key=key).to_csv(os.path.join(OUT, "runs", f"{key}_exact_i{inc:g}.csv"), index=False)
        df = pd.concat(parts, ignore_index=True)
        df.insert(0, "key", key)
        df.insert(1, "family", fam)
        df.insert(2, "label", lab)
        df["amp"] = amp
        df["W0"] = 7.0 if key == "ref_W7" else W0
        df["rt_rh"] = m.r_t / rh
        df["acceptance"] = info["acceptance"]
        df.to_csv(fcsv, index=False)
        sel = df[(df.incl == 35) & (df.R_rh > 1.5) & (df.R_rh < 8)]
        print(f"   i=35, 1.5-8 R_h: vT/sR={sel.vT_sR.mean():.2f} sT/sR={sel.sT_sR.mean():.2f} h3T={sel.h3T.mean():+.3f} "
              f"kggT={sel.kggT.mean():+.2f} kggR={sel.kggR.mean():+.2f} h3R={sel.h3R.mean():+.3f} "
              f"A/s={sel.A_srot.mean():.2f} eps={sel.eps.mean():.3f} acc={info['acceptance']:.2f} ({time.time() - t:.0f}s)",
              flush=True)


# ===================================================================== validation
def validate():
    """1. rotframe orientation average vs the closed form T.26 (rigid King);
    2. sampler vs exact axisymmetric moments (3-D binned and projected at 35 deg) for a strong
       rigid rotator, a differential rotator and a kappa-tanh model."""
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)
    om = 0.08
    h_exact = h_rigid_rotator_king(om)
    h_tab = orientation_average_h(rotframe_full(F1K, h_isotropic(), shift_rigid(om)), F1K, W0)
    E = -np.geomspace(1e-3, W0, 50)[:, None]
    L = np.geomspace(1e-3, 60, 50)[None, :]
    rel = np.abs(h_tab(E, L) / h_exact(E, L) - 1)
    log(f"V1 rotframe orientation average vs T.26 (omega={om}): max rel diff {rel.max():.2e}, median {np.median(rel):.2e}")
    from gcdf.axisym import moments_axisym
    rhK = king(W0)[1]
    cases = {"rigid omega=0.08": mk_rigid()(0.08),
             "differential u_max=1.5 L1=0.3R_h": mk_diff(0.3)(1.5),
             "tanh kappa=1 L0=0.01R_h": mk_tanh(0.01)(1.0),
             "rot-frame Omega(eps) p=2": mk_rotframe(h_isotropic(), lambda a: shift_energy(a, W0, 2.0))(0.2)}
    for name, (m, rot, f_full) in cases.items():
        s = sample_full(f_full, m, 1_000_000, seed=3, return_info=True)
        info = s.pop("info")
        r = np.sqrt(s["x"] ** 2 + s["y"] ** 2 + s["z"] ** 2)
        Rc = np.hypot(s["x"], s["y"])
        st = Rc / r
        vphi = (s["x"] * s["vy"] - s["y"] * s["vx"]) / Rc
        rh = proj_rh(m)
        worst = 0.0
        msg = []
        for rr in (0.5, 1.0, 2.0, 4.0):
            for lo, hi in ((0.3, 0.4), (0.93, 0.97)):
                sel = (r > rr * rh / 1.05) & (r < rr * rh * 1.05) & (st >= lo) & (st < hi)
                sm = st[sel].mean() if sel.any() else 0.5
                mo = moments_axisym(f_full, 0.0, m.pot, np.array([rr * rh]), np.array([sm]))
                v_ex = mo["rvph"][0] / mo["rho"][0]
                s_ex = np.sqrt(mo["rvph2"][0] / mo["rho"][0] - v_ex ** 2)
                v_mc, s_mc = vphi[sel].mean(), vphi[sel].std()
                err = np.std(vphi[sel]) / np.sqrt(sel.sum())
                worst = max(worst, abs(v_mc - v_ex) / err)
                msg.append(f"r={rr}R_h s={sm:.2f}: <v_phi> {v_mc:.3f} vs {v_ex:.3f}, sig_phi {s_mc:.3f} vs {s_ex:.3f}")
        # flattening: star counts in an equatorial (|cos theta| < 0.2) and a polar (|cos theta| > 0.8)
        # band of equal solid angle, in the shell 1.8-2.2 R_h, vs the exact rho(r, theta)
        ct = np.abs(s["z"]) / r
        sel = (r > 1.8 * rh) & (r < 2.2 * rh)
        ratio_mc = np.sum(sel & (ct < 0.2)) / max(np.sum(sel & (ct > 0.8)), 1)
        cq = np.linspace(0.02, 0.18, 5)
        rr_ = np.full(5, 2 * rh)
        rho_eq = moments_axisym(f_full, 0.0, m.pot, rr_, np.sqrt(1 - cq ** 2))["rho"].mean()
        rho_pol = moments_axisym(f_full, 0.0, m.pot, rr_, np.sqrt(1 - (cq + 0.8) ** 2))["rho"].mean()
        log(f"V2 {name}: acceptance {info['acceptance']:.3f}, w_max {info['w_max']:.2f}; max |<v_phi> MC - exact|/err = {worst:.1f}")
        for t in msg:
            log("     " + t)
        log(f"     N(equator)/N(pole) band ratio at 2 R_h: MC {ratio_mc:.3f} vs exact {rho_eq / rho_pol:.3f}")
        # projected at 35 deg
        d = measure(s, 35.0, np.random.default_rng(1), fits=False)
        ex = exact_curves(m, rot, float(np.median(np.hypot(*[incline(s, 35.0)[k] for k in ('x', 'y')]))), 35.0)
        vx = np.interp(np.log(d.R_rh), np.log(ex.R_rh), ex.vT_sR)
        sx = np.interp(np.log(d.R_rh), np.log(ex.R_rh), ex.sT_sR)
        ok = (d.R_rh > 0.6) & (d.R_rh < 6)
        log(f"     projected 35 deg, 0.6-6 R_h: max |vT/sR MC - exact| = {np.max(np.abs(d.vT_sR - vx)[ok]):.3f}, "
            f"max |sT/sR MC - exact| = {np.max(np.abs(d.sT_sR - sx)[ok]):.3f}  (rings narrowed by rescaling)")
    open(os.path.join(OUT, "validation.txt"), "w").write("\n".join(lines) + "\n")


# ===================================================================== figures
def load_data():
    """Gaia results of the four rotating clusters, signed and normalised like the model measurements."""
    rows = []
    for n, lab in (("NGC104", "47 Tuc"), ("NGC5139", "omega Cen"), ("NGC5904", "M5"), ("NGC6656", "M22")):
        d = pd.read_csv(os.path.join(ROOT, "figures", "gaia_qual", f"{n}_shape.csv"))
        d = d[d.err_scale == 1.0].copy()
        sg = np.sign(d.mT_g)
        rows.append(pd.DataFrame(dict(cluster=lab, R_rh=d.R_rh, vT_sR=np.abs(d.mT_g) / d.sR_g, sT_sR=d.sT_g / d.sR_g,
                                      h3T=d.h3T * sg, e_h3T=d.e_h3T, h3R=d.h3R, e_h3R=d.e_h3R,
                                      kggT=d.kggT, e_kggT=d.e_kggT, kggR=d.kggR, e_kggR=d.e_kggR,
                                      dk=d.kggT - d.kggR, e_dk=np.hypot(d.e_kggT, d.e_kggR))))
    return pd.concat(rows, ignore_index=True)


def pretty(label):
    """Model description with proper symbols instead of the spelled-out names used in the csv files."""
    for a, b in (("Omega0", "Ω₀"), ("Omega", "Ω"), ("omega", "ω"), ("sigma", "σ"), ("kappa", "κ"), ("eps", "ε"),
                 ("W0", "W₀"), ("L0", "L₀"), ("L1", "L₁"), ("r0", "r₀"), ("r_a", "rₐ"), ("R_h", "Rₕ"), ("=", " = ")):
        label = label.replace(a, b)
    return label


def figs():
    """Collect the model runs, write model_curves.csv and summary.csv, and draw the four figures."""
    import glob
    runs = [pd.read_csv(f) for f in sorted(glob.glob(os.path.join(OUT, "runs", "*.csv"))) if "_exact_" not in f]
    df = pd.concat(runs, ignore_index=True)
    df["dk"] = df.kggT - df.kggR
    df.to_csv(os.path.join(OUT, "model_curves.csv"), index=False)
    data = load_data()
    tuc = data[data.cluster == "47 Tuc"]
    # summary table at i = 35 and i = 0 over 1.5-8 R_h
    summ = []
    for (key, inc), g in df.groupby(["key", "incl"]):
        g = g[(g.R_rh > 1.5) & (g.R_rh < 8.5)]
        if not len(g) or inc == 90:
            continue
        summ.append(dict(key=key, family=g.family.iloc[0], label=g.label.iloc[0], incl=inc, amp=g.amp.iloc[0],
                         vT_sR=g.vT_sR.mean(), sT_sR=g.sT_sR.mean(), tot_sR=g.tot_sR.mean(), h3T=g.h3T.mean(),
                         h3T_min=g.h3T.min(), skewT=g.skewT.mean(), kggT=g.kggT.mean(), kggR=g.kggR.mean(),
                         dk=g.dk.mean(), vT_slope=np.polyfit(np.log(g.R_rh), g.vT_sR, 1)[0],
                         h3R=g.h3R.mean(), A_srot=g.A_srot.mean(), eps=g.eps.mean(), rt_rh=g.rt_rh.iloc[0]))
    summ = pd.DataFrame(summ).sort_values(["incl", "family", "key"])
    summ.to_csv(os.path.join(OUT, "summary.csv"), index=False)
    pd.set_option("display.width", 250)
    print(summ.round(3).to_string(index=False))
    t = tuc[(tuc.R_rh > 1.5)]
    print(f"\n47 Tuc 1.8-8 r_h: vT/sR={t.vT_sR.mean():.2f} sT/sR={t.sT_sR.mean():.2f} "
          f"tot={np.sqrt(t.vT_sR ** 2 + t.sT_sR ** 2).mean():.2f} h3T={t.h3T.mean():+.3f} "
          f"kggT={t.kggT.mean():+.2f} kggR={t.kggR.mean():+.2f} dk={t.dk.mean():+.2f} "
          f"vT_slope={np.polyfit(np.log(t.R_rh), t.vT_sR, 1)[0]:+.2f}")

    fam_col = {"0 doc reference": "#888888", "1 King+tanh": "#257de0", "2 rigid": "#ec4647", "3 differential": "#f4b400",
               "4 rot. frame": "#6a4ce2", "5 two-component": "#1aa260"}
    panels = [("vT_sR", r"rotation $\langle v_T\rangle/\sigma_R$"), ("sT_sR", r"$\sigma_T/\sigma_R$ (about mean)"),
              ("h3T", r"skewness $h_3$ of $v_T$"), ("kggT", r"excess kurtosis of $v_T$"),
              ("kggR", r"excess kurtosis of $v_R$"), ("dk", r"kurtosis $T-R$"), ("h3R", r"$h_3$ of $v_R$ (test: 0)")]
    for inc in (35.0, 0.0):
        groups = list(dict.fromkeys(df.family))
        fig, ax = plt.subplots(len(panels), len(groups), figsize=(3.2 * len(groups), 2.3 * len(panels)), sharex=True,
                               sharey="row", squeeze=False)
        for j, fam in enumerate(sorted(groups)):
            sub = df[(df.family == fam) & (df.incl == inc)]
            for k, (key, g) in enumerate(sub.groupby("key")):
                ls = ["-", "--", ":", "-.", (0, (5, 1)), (0, (1, 1))][k % 6]
                for i, (col, ylab) in enumerate(panels):
                    a = ax[i, j]
                    a.plot(g.R_rh, g[col], ls=ls, color=fam_col.get(fam, "k"), lw=1.4,
                           label=pretty(g.label.iloc[0]) if i == 0 else None)
            for i, (col, ylab) in enumerate(panels):
                a = ax[i, j]
                e = {"h3T": "e_h3T", "kggT": "e_kggT", "kggR": "e_kggR", "h3R": "e_h3R", "dk": "e_dk"}.get(col)
                a.errorbar(tuc.R_rh, tuc[col], tuc[e] if e else None, fmt="o", ms=3, color="k", zorder=5)
                if col in ("h3T", "h3R"):
                    a.axhline(0, color="0.7", lw=0.6)
                a.set_xscale("log")
                if j == 0:
                    a.set_ylabel(ylab)
            ax[0, j].set_title({"0 doc reference": "King, reference rotation", "1 King+tanh": "King + tanh(Lz) rotation",
                                "2 rigid": "rigid rotation", "3 differential": "differential rotation",
                                "4 rot. frame": "rotating frame", "5 two-component": "two components"}[fam], fontsize=9)
            h, lab = ax[0, j].get_legend_handles_labels()
            ax[-1, j].legend(h, lab, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.3))
            ax[-1, j].set_xlabel(r"projected radius $R/R_h$")
        ax[0, 0].set_xlim(0.4, 11)
        fig.suptitle(f"Rotating model families (lines) against 47 Tuc (points), rotation axis {inc:g}° from the line of sight\n"
                     r"(only the rotation amplitude is set to the data, at 35°; $h_3<0$: tail against the rotation)", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.985))
        fig.savefig(os.path.join(OUT, f"families_i{inc:g}.png"), dpi=110)
        plt.close(fig)

    # compact h3-vs-kappa plane at i = 35
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
    s35 = summ[summ.incl == 35]
    for _, r in s35.iterrows():
        c = fam_col.get(r.family, "k")
        ax[0].scatter(r.dk, r.h3T, color=c, s=30)
        ax[1].scatter(r.vT_sR, r.h3T, color=c, s=30)
        if r.key.startswith("rf_OmE_p") and "michie" not in r.key:
            name = f"p = {r.key.split('_p')[1]}"
            ax[0].annotate(name, (r.dk, r.h3T), fontsize=7, xytext=(5, 3), textcoords="offset points")
            ax[1].annotate(name, (r.vT_sR, r.h3T), fontsize=7, xytext=(5, 3), textcoords="offset points")
    for cl, mk in (("47 Tuc", "*"), ("omega Cen", "D"), ("M5", "s"), ("M22", "^")):
        t = data[(data.cluster == cl) & (data.R_rh > 1.2)]
        ax[0].errorbar(t.dk.mean(), t.h3T.mean(), t.h3T.std() / np.sqrt(len(t)), t.dk.std() / np.sqrt(len(t)),
                       fmt=mk, color="k", ms=9, label=cl.replace("omega", "ω"))
        ax[1].errorbar(t.vT_sR.mean(), t.h3T.mean(), fmt=mk, color="k", ms=9, label=cl)
    for a in ax:
        a.axhline(0, color="0.7", lw=0.6)
        a.set_ylabel(r"skewness $h_3$ of $v_T$  (< 0: tail against the rotation)")
    ax[0].set_xlabel(r"excess kurtosis, tangential $-$ radial")
    ax[1].set_xlabel(r"rotation $\langle v_T\rangle/\sigma_R$")
    for fam, c in fam_col.items():
        ax[0].plot([], [], "o", color=c, ms=5, label=fam[2:].replace("doc reference", "reference King + tanh").replace("rot. frame", "rotating frame (p: Ω ∝ εᵖ)"))
    h, lab = ax[0].get_legend_handles_labels()
    ax[1].legend(h, lab, fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.suptitle(r"Can a rotating model reproduce the observed skewness? Means over 1.5–8 $R_h$: models at 35° (colours: family), data (black)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "h3_kappa_plane.png"), dpi=110)
    plt.close(fig)

    # other clusters, qualitative
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for cl, mk in (("47 Tuc", "o"), ("omega Cen", "D"), ("M5", "s"), ("M22", "^")):
        t = data[data.cluster == cl]
        for a, col in zip(ax, ("vT_sR", "h3T", "kggT")):
            a.plot(t.R_rh, t[col], mk + "-", ms=4, lw=0.8, label=cl.replace("omega", "ω"))
    for a, (col, ylab) in zip(ax, [panels[0], panels[2], panels[3]]):
        a.set_xscale("log")
        a.set_xlabel(r"projected radius $R/r_h$")
        a.set_xticks([1.5, 2, 3, 5, 8], ["1.5", "2", "3", "5", "8"])
        a.set_xticks([], minor=True)
        a.set_ylabel(ylab)
    ax[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "data_rotators.png"), dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    a = sys.argv[1:]
    cmd = a[0] if a else "run"
    if cmd == "validate":
        validate()
    elif cmd == "run":
        run(a[1:] or None)
    elif cmd == "figs":
        figs()
    elif cmd == "list":
        for k, v in specs().items():
            print(k, v[:2])
