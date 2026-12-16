"""Validation of fixed-density (Mode I) models, gcdf/mode1.py (THEORY §17).

M1  Isotropic King W0=7: rho_*(r) of the Mode II model, re-inverted, gives back its moments.
M2  Cuddeford-Louis (radial and tangential, truncated): same h -> same f1, rho, sigma, beta.
M3  Black hole, fixed-rho mode: rho = rho_* beyond ~10 r_infl, Bahcall-Wolf slope 7/4 and
    <v^2> r / M_bh -> 1.09 (Binney 8.38c) deep inside, f >= 0, isotropic centre.
M4  Black hole + radial CL anisotropy: same checks; beta -> 0 inside r_infl.
M5  Dark matter: rho_* unchanged (it is fixed), f >= 0 for a modest halo, sigma rises outside.
M6  VDF table from a Mode I model agrees with its own projected moments.

Usage: PYTHONPATH=. .venv/Scripts/python tests/validate_mode1.py
"""
import sys
import time
import warnings
import numpy as np

sys.path.insert(0, ".")
warnings.filterwarnings("ignore")
from gcdf.df import f1_lowered_isothermal, h_isotropic, h_cuddeford_louis
from gcdf.selfconsistent import solve_mode2
from gcdf.mode1 import density_from_mode2, build_mode1, plummer_halo
from gcdf.vdf import vdf_table

RES = []


def check(name, val, tol):
    """Record one test and print PASS or FAIL: it passes if val is finite and within tol."""
    ok = bool(np.isfinite(val) and val <= tol)
    RES.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {val:.3g} (tol {tol:g})", flush=True)


f1K = f1_lowered_isothermal(1.0)
t0 = time.time()

# M1, M2 -------------------------------------------------------------------------------
for ra, al in [(np.inf, 0.0), (10.0, 1.0), (5.0, 0.5), (3.0, -0.5), (1.0, -1.0)]:
    h = h_isotropic() if al == 0 else h_cuddeford_louis(ra, al)
    m2 = solve_mode2(f1K, h, 7.0)
    M = build_mode1(density_from_mode2(m2), m2.r_t, ra=ra, alpha=al)
    r = np.geomspace(0.01 * m2.r_t, 0.95 * m2.r_t, 16)
    a, b = m2.moments(r), M.moments(r)
    tag = "M1 isotropic" if al == 0 else f"M2 CL ra={ra:g} alpha={al:+g}"
    check(f"{tag}: rho", np.max(np.abs(b["rho"] / a["rho"] - 1)), 5e-3)
    check(f"{tag}: sigma_r^2", np.max(np.abs(b["sigma_r2"] / a["sigma_r2"] - 1)), 3e-3)
    check(f"{tag}: beta", np.max(np.abs(b["beta"] - a["beta"])), 2e-3)
    check(f"{tag}: f1 >= 0 (min/max)", max(-M.g_neg, 0.0), 1e-6)

# M3, M4 -------------------------------------------------------------------------------
m = solve_mode2(f1K, h_isotropic(), 7.0)
rho = density_from_mode2(m)
M0 = build_mode1(rho, m.r_t)
for ra, al in [(np.inf, 0.0), (5.0, 0.5)]:
    Mref = M0 if al == 0 else build_mode1(rho, m.r_t, ra=ra, alpha=al)
    for mu in (0.003, 0.02):
        M = build_mode1(rho, m.r_t, ra=ra, alpha=al, M_bh=mu * M0.M_star)
        tag = f"M{3 if al == 0 else 4} BH mu={mu}{'' if al == 0 else f' + CL ra={ra:g} a={al:g}'}"
        ri = M.r_infl
        rin = np.geomspace(1e-4 * ri, 1e-2 * ri, 4)
        rout = np.concatenate([[10 * ri], np.geomspace(0.1 * m.r_t, 0.9 * m.r_t, 5)])
        mi = M.moments(rin, nv=160)
        mo, mo0 = M.moments(rout), Mref.moments(rout)
        slope = np.gradient(np.log(mi["rho"]), np.log(rin))
        check(f"{tag}: inner slope -7/4", np.max(np.abs(slope + 1.75)), 0.02)
        v2 = (mi["sigma_r2"] + mi["sigma_t2"]) * rin / M.M_bh
        check(f"{tag}: <v^2> r/M_bh -> 1.09", np.abs(v2[0] / 1.0913 - 1), 0.01)
        check(f"{tag}: central beta = 0", np.max(np.abs(mi["beta"])), 0.01)
        check(f"{tag}: rho = rho_* beyond 10 r_infl", np.max(np.abs(mo["rho"] / mo0["rho"] - 1)), 5e-3)
        check(f"{tag}: f1 >= 0", max(-M.g_neg, 0.0), 1e-6)

# M5 -----------------------------------------------------------------------------------
for Mdm_frac, adm_frac in [(0.3, 0.5), (1.0, 1.0)]:
    halo = plummer_halo(Mdm_frac * M0.M_star, adm_frac * m.r_t)
    M = build_mode1(rho, m.r_t, rho_dm=halo)
    r = np.geomspace(0.01 * m.r_t, 0.9 * m.r_t, 12)
    a, b = M0.moments(r), M.moments(r)
    tag = f"M5 DM Plummer M={Mdm_frac:g} M_*, a={adm_frac:g} r_t (M_DM(<r_t)={M.M_dm_rt / M.M_star:.2f} M_*)"
    check(f"{tag}: rho fixed", np.max(np.abs(b["rho"] / a["rho"] - 1)), 5e-3)
    check(f"{tag}: f1 >= 0", max(-M.g_neg, 0.0), 1e-6)
    check(f"{tag}: sigma_r rises at 0.9 r_t (ratio-1 > 0.1)", -(b["sigma_r2"][-1] / a["sigma_r2"][-1] - 1.1), 0.0)

# M6 -----------------------------------------------------------------------------------
M = build_mode1(rho, m.r_t, ra=5.0, alpha=0.5, M_bh=0.01 * M0.M_star)
T = vdf_table(M, R=np.geomspace(0.05, 0.8 * m.r_t, 8), n=34, keep3=False)
P = M.project(T.R)
check("M6 VDF table vs projected sigma_los^2 (Mode I, BH + CL)",
      np.max(np.abs(T.mom["sz2"] / P["sig_los"] ** 2 - 1)), 0.02)

# M7: cored cluster (M4's best King shape): the cusp stays small and the BH RAISES the dispersion everywhere inside
mc = solve_mode2(f1_lowered_isothermal(2.25), h_isotropic(), 4.5)
rc = density_from_mode2(mc)
C0 = build_mode1(rc, mc.r_t)
Rc = np.array([0.03, 0.1, 0.2, 0.3, 0.5])
for mu in (0.002, 0.01):
    Cb = build_mode1(rc, mc.r_t, M_bh=mu * C0.M_star)
    check(f"M7 cored, BH mu={mu}: sigma_los above no BH at 0.03-0.5 r0 (min ratio - 1 > 0)",
          -float(np.min(Cb.project(Rc)["sig_los"] / C0.project(Rc)["sig_los"] - 1)), 0.0)
    check(f"M7 cored, BH mu={mu}: cusp mass < 1.5 M_bh", Cb.M_cusp / Cb.M_bh, 1.5)
    check(f"M7 cored, BH mu={mu}: f1 >= 0", max(-Cb.g_neg, 0.0), 1e-6)

print(f"\n{sum(RES)}/{len(RES)} passed ({time.time() - t0:.0f} s)")
