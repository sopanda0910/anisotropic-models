"""Validation of the rigid-rotator family and of the model -> observable layer.

O1  rigid rotator: closed-form even part h(E, L) vs numerical orientation average
O2  rigid rotator: streaming rho<v_phi> from H(E, L, s) vs brute-force 3D velocity integral
O3  rigid rotator: <v_phi> -> omega R near the centre (Maxwellian in a rotating frame)
O4  observables: annulus-measured sigma_R, sigma_T (about the mean), <v_T>, sigma_los and
    A_los from a Monte Carlo sample viewed at 35 deg inclination vs ShapeCurves
O5  scaling: fit_scales recovers (r0, v0, d) from a noiseless mock of the model itself
O6  differential rotator: tabulated orientation average (L1 = inf) vs closed-form rigid rotator
O7  axisym moments of the full f(E, L, Lz) vs brute-force 3-D velocity grid (differential rotator)
O8  axisym projection = spherical projection for the kappa family (where both are exact)

Run from the project root:  PYTHONPATH=. .venv/Scripts/python tests/validate_observe.py
"""
import os
import sys
import time
import warnings
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")
from gcdf.df import f1_lowered_isothermal, h_isotropic
from gcdf.selfconsistent import solve_mode2
from gcdf.rotation import (RotatingDF, h_rigid_rotator_king, rigid_rotator_king, rho_vphi)
from gcdf.sample import sample
from gcdf.observe import ShapeCurves, Scales, fit_scales, predict

FIG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures", "observe")
os.makedirs(FIG, exist_ok=True)
RESULTS = []


def check(name, err, tol):
    """Record one test and print PASS or FAIL: it passes if err is finite and within tol."""
    ok = bool(np.isfinite(err) and err <= tol)
    RESULTS.append((name, err, tol, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:70s} err = {err:.2e} (tol {tol:.0e})", flush=True)


def info(msg):
    RESULTS.append((msg, np.nan, np.nan, None))
    print("INFO  " + msg, flush=True)


f1K = f1_lowered_isothermal(1)

# ---------------------------------------------------------------- O1 closed-form even part
omega = 0.3
h = h_rigid_rotator_king(omega)
mu, wmu = np.polynomial.legendre.leggauss(400)
errs = []
for eps in [0.05, 0.5, 2.0, 6.0]:
    for L in [0.01, 0.5, 3.0, 20.0]:
        full = np.where(eps + omega * L * mu > 0, np.expm1(np.maximum(eps + omega * L * mu, 0)), 0.0)
        num = 0.5 * np.sum(wmu * full) / np.expm1(eps)
        errs.append(abs(h(-eps, L) / num - 1))
check("O1 rigid rotator: closed-form f_even vs numerical orientation average", max(errs), 2e-3)

# ---------------------------------------------------------------- O2/O3 rigid rotator streaming
m_rr = solve_mode2(f1K, h_rigid_rotator_king(omega), 7)
rr = rigid_rotator_king(m_rr, omega)
r_test, st = 2.0, 0.8
mine = float(rho_vphi(rr, m_rr.pot, [r_test], [st])[0])
# brute force: Cartesian velocity grid at (r, theta) with the axis along z, point in x-z plane
phi = float(m_rr.pot.phi(r_test))
vmax = np.sqrt(2 * (0 - phi))
n = 120
g = (np.arange(n) + 0.5) / n * 2 * vmax - vmax
VX, VY, VZ = np.meshgrid(g, g, g, indexing="ij")
pos = np.array([r_test * st, 0.0, r_test * np.sqrt(1 - st**2)])
E = 0.5 * (VX**2 + VY**2 + VZ**2) + phi
Lvec = np.stack([pos[1] * VZ - pos[2] * VY, pos[2] * VX - pos[0] * VZ, pos[0] * VY - pos[1] * VX])
Lmag = np.sqrt((Lvec**2).sum(0))
Lz = Lvec[2]
f = np.where(E < 0, rr(E, Lmag, Lz), 0.0)
dv3 = (g[1] - g[0]) ** 3
brute = float(np.sum(f * VY) * dv3)          # v_phi = v_y at azimuth 0
check("O2 rigid rotator: rho<v_phi> from H vs brute-force velocity grid", abs(mine / brute - 1), 1e-2)
r_in = np.array([0.05, 0.1, 0.2])
from gcdf.rotation import mean_vphi
vphi = mean_vphi(rr, m_rr.pot, r_in, np.full(3, np.pi / 2))
check("O3 rigid rotator: <v_phi>/(omega R) -> 1 near the centre (r = 0.05 r0)", abs(vphi[0] / (omega * r_in[0]) - 1), 2e-2)
info(f"O3 <v_phi>/(omega R) at r = {r_in.tolist()}: {np.round(vphi / (omega * r_in), 4).tolist()}")

# ---------------------------------------------------------------- O4 observables vs Monte Carlo
m = solve_mode2(f1K, h_isotropic(), 5)
rdf = RotatingDF(m.df, kappa=0.8, L0=0.5)
incl = 35.0
t = time.time()
cur = ShapeCurves(m, rdf, incl, R=np.geomspace(0.2, 0.7 * m.r_t, 14))
info(f"O4 ShapeCurves with rotation: {time.time() - t:.0f}s")
N = 400_000
smp = sample(m.df, m.pot, N, r_max=m.r_t * 0.999, rdf=rdf, seed=11)
a = np.radians(incl)          # rotate axis +z -> (0, sin i, cos i): rotation about x by -i
c, s = np.cos(-a), np.sin(-a)
Rx = np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
P = Rx @ np.stack([smp["x"], smp["y"], smp["z"]])
V = Rx @ np.stack([smp["vx"], smp["vy"], smp["vz"]])
check("O4 frame: rotation axis maps to (0, sin i, cos i)", float(np.abs(Rx @ [0, 0, 1] - [0, np.sin(a), np.cos(a)]).max()), 1e-12)
Rsky = np.hypot(P[0], P[1])
pa = np.arctan2(P[1], P[0])
vT = -np.sin(pa) * V[0] + np.cos(pa) * V[1]
vR = np.cos(pa) * V[0] + np.sin(pa) * V[1]
vz = V[2]
edges = np.geomspace(0.25, 0.6 * m.r_t, 9)
rows = []
for lo, hi in zip(edges[:-1], edges[1:]):
    k = (Rsky >= lo) & (Rsky < hi)
    Rm = float(np.median(Rsky[k]))
    nk = k.sum()
    mc = dict(sig_R=vR[k].std(), sig_T=vT[k].std(), vT=vT[k].mean(), sig_los=vz[k].std(),
              A_los=2 * np.abs(np.mean(vz[k] * np.exp(1j * pa[k]))))
    th = {key: float(cur.at(np.array([Rm]), key)[0]) for key in mc}
    rows.append((Rm, nk, mc, th))
for key, tol in [("sig_R", 0.02), ("sig_T", 0.02), ("sig_los", 0.02)]:
    e = max(abs(r[2][key] / r[3][key] - 1) for r in rows)
    check(f"O4 MC vs ShapeCurves: {key} (rel., 8 annuli, N={N})", e, tol)
# Mean-velocity terms: absolute error in units of the local dispersion. A_los (a first
# Fourier moment) has seed-to-seed MC scatter of ~0.007 sigma per annulus at N = 4e5, about
# twice the per-star bootstrap error: the sampler draws velocities from per-shell tables,
# so its noise is not independent from star to star. The mean of 4 seeds (1.6e6 stars)
# agrees with the model to <= 0.002 sigma in all annuli (checked separately); tolerance 5x.
for key, tol in [("vT", 0.02), ("A_los", 0.04)]:
    e = max(abs(abs(r[2][key]) - r[3][key]) / r[3]["sig_R"] for r in rows)
    check(f"O4 MC vs ShapeCurves: |{key}| (abs., in units of sigma)", e, tol)
for r in rows:
    info(f"O4 R={r[0]:.2f} n={r[1]}: " + ", ".join(f"{k} MC {r[2][k]:+.3f} / model {r[3][k]:.3f}" for k in r[2]))

# ---------------------------------------------------------------- O5 scale recovery
true = Scales(0.4, 9.0, 4.5)
data = {"params": dict(D=4.4, eD=0.1, rhl_arcmin=0.4 * cur.r_half, sig0=9.0), "sets": []}
for key, unit in [("sig_R", "masyr"), ("sig_T", "masyr"), ("vT", "masyr"), ("sig_los", "kms"), ("A_los", "kms")]:
    Rb = np.geomspace(0.3, 0.6 * m.r_t, 10) * true.r0
    val = predict(cur, true, Rb, key, unit)
    data["sets"].append(dict(label=key, key=key, unit=unit, R=Rb, value=val, err=0.01 * np.abs(val) + 1e-4))
sc, c2, parts, nd = fit_scales(cur, data, floor=0.0)
check("O5 fit_scales recovers r0", abs(sc.r0 / true.r0 - 1), 1e-3)
check("O5 fit_scales recovers v0", abs(sc.v0 / true.v0 - 1), 1e-3)
check("O5 fit_scales recovers d (PM vs LOS)", abs(sc.d / true.d - 1), 2e-3)

# ---------------------------------------------------------------- O6-O8 differential rotator, axisym
from gcdf.rotation import u_differential, h_orientation_average, differential_rotator_king
from gcdf.axisym import moments_axisym, AxisymTable
hu = h_orientation_average(u_differential(0.1, np.inf), 8.5)
hr = h_rigid_rotator_king(0.1)
EE, LL = np.meshgrid(-np.array([0.01, 0.3, 2, 5, 8]), np.array([0.01, 1, 5, 20, 60]))
check("O6 orientation-average table (L1=inf) vs closed-form rigid rotator", float(np.max(np.abs(hu(EE, LL) / hr(EE, LL) - 1))), 1e-2)
W0 = 8.5
u = u_differential(2 * 1.0 / 10.4, 10.4)
m2 = solve_mode2(f1K, h_orientation_average(u, W0), W0)
rot2 = differential_rotator_king(m2, u)
r0_, s0_ = 5.0, 0.9
mo = moments_axisym(rot2, 0.0, m2.pot, [r0_], [s0_], nv=96, n_psi=64)
phi = float(m2.pot.phi(r0_))
vmax = np.sqrt(-2 * phi)
n = 140
g = (np.arange(n) + 0.5) / n * 2 * vmax - vmax
VX, VY, VZ = np.meshgrid(g, g, g, indexing="ij")
pos = np.array([r0_ * s0_, 0, r0_ * np.sqrt(1 - s0_**2)])
E = 0.5 * (VX**2 + VY**2 + VZ**2) + phi
Lv = np.stack([pos[1] * VZ - pos[2] * VY, pos[2] * VX - pos[0] * VZ, pos[0] * VY - pos[1] * VX])
fb = np.where(E < 0, rot2(E, np.sqrt((Lv**2).sum(0)), Lv[2]), 0.0) * (g[1] - g[0]) ** 3
er = pos / r0_
eph = np.array([0, 1.0, 0])
eth = np.cross(eph, er)
vr = VX * er[0] + VY * er[1] + VZ * er[2]
vth = VX * eth[0] + VY * eth[1] + VZ * eth[2]
bf = dict(rho=fb.sum(), rvr2=(fb * vr**2).sum(), rvth2=(fb * vth**2).sum(), rvph2=(fb * VY**2).sum(), rvph=(fb * VY).sum())
check("O7 axisym moments (rho, <vr2>, <vth2>, <vph2>, <vph>) vs brute force", max(abs(mo[k][0] / bf[k] - 1) for k in bf), 1e-3)
Rr = np.geomspace(0.2, 0.5 * m.r_t, 10)
ref = ShapeCurves(m, rdf, 35.0, R=Rr, method="spherical", n_pa=32, nz=600, n_r_table=120, n_s=21)
ax_ = ShapeCurves(m, rdf, 35.0, R=Rr, method="axisym")
for k in ["sig_R", "sig_T", "sig_los"]:
    check(f"O8 axisym vs spherical projection, kappa family: {k} (R < 0.5 r_t)", float(np.max(np.abs(ax_.__dict__[k] / ref.__dict__[k] - 1))), 1e-2)
for k in ["vT", "A_los"]:
    check(f"O8 axisym vs spherical projection, kappa family: {k} (R < 0.5 r_t)", float(np.max(np.abs(ax_.__dict__[k] / ref.__dict__[k] - 1))), 1e-2)
check("O8 kappa family is round: max |ellipticity|", float(np.max(np.abs(ax_.eps))), 1e-3)

with open(os.path.join(FIG, "results.txt"), "w", encoding="utf-8") as fh:
    for name, err, tol, ok in RESULTS:
        tag = "INFO" if ok is None else ("PASS" if ok else "FAIL")
        fh.write(f"{tag}\t{name}\t{err:.3e}\t{tol}\n")
print(f"\n{sum(1 for *_, ok in RESULTS if ok)} passed, {sum(1 for *_, ok in RESULTS if ok is False)} failed")
