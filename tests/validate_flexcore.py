"""Validation of the extra freedom in the fixed-density models (THEORY §23): central anisotropy zone, free cusp slope
and size, flexible core density. Uses M4's counts-only escaper density (data/interim/NGC6121_fixed_rho.json) as the
base model; nothing is fitted.

X1  Central zone and outer anisotropy: the solved f reproduces the fixed density (direct moments), beta follows the
    zones (isotropic centre, beta_in in the middle, falling towards alpha outside). A radial zone that starts close
    to the flat core (r_in = 0.3 r0, beta_in = 0.3) has no f >= 0: radial orbits from outside would over-fill the
    core, so the most bound stars would need f < 0. Positivity must reject it.
X2  Projection kernel: the dispersions read from the velocity tables equal the line-of-sight projection of the
    intrinsic moments of the same f (checks the new two-factor kernel in gcdf/clcore.py).
X3  Free cusp slope: around a 1% black hole the density rises as r^-gamma, sigma_r^2 r / (G M_bh) -> 1/(1 + gamma)
    (isotropic Jeans in a Kepler potential; 4/11 for Bahcall-Wolf), and f >= 0 for gamma > 1/2.
X4  Cusp-anisotropy condition: with the anisotropic zone inside the black hole's cusp (r_in = 1e-5 r0 to
    ra = 0.1 r_join, isotropic beyond), an f >= 0 exists only if beta_in < gamma - 1/2 (for f ~ L^(-2 beta) eps^p in
    a Kepler potential, gamma = p + 3/2 + beta and p > -1). Printed as a map; the test is that the boundary is where
    theory puts it. Limited to beta_in <= 0.5: beyond that the angle integral is nearly singular and the inversion
    residual reaches 30-90% even where theory allows a model, so fits must keep beta_in <= 0.5.
X6  Star counts (scripts/fixed_rho.py Counts.shape) see the same density as the velocities: unchanged without the
    new options or with c = 0; with them, the counted profile equals the escaper model + correction + cusp.
X5  Flexible core: c = 0 changes nothing; Poisson's equation holds for c != 0; the projected excess equals a
    brute-force line-of-sight sum; the full model (correction + black hole + cusp + both anisotropy zones) keeps the
    target surface density.

Usage: PYTHONPATH=. .venv/Scripts/python tests/validate_flexcore.py
"""

import sys
import json
import time
import warnings
import numpy as np

sys.path.insert(0, ".")
warnings.filterwarnings("ignore")
from gcdf.clcore import CLForm, BoundBase  # noqa: E402
from gcdf.escapers import Escaper, _rho, tail  # noqa: E402
from gcdf.flexcore import ShapedBase, projected_excess, surface_excess  # noqa: E402

RES = []


def check(name, val, tol):
    """Record one test and print PASS or FAIL: it passes if val is finite and within tol."""
    ok = bool(np.isfinite(val) and val <= tol)
    RES.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {val:.3g} (tol {tol:g})", flush=True)


def table_dispersions(F):
    """sigma_R^2, sigma_T^2 (on the sky) and sigma_los^2 at F.R from the velocity tables (cell centres)."""
    h = F.n // 2
    dv = 2 * F.V / F.n
    v = (np.arange(h) + 0.5)[None, :] * dv[:, None]  # (nR, h)
    pm, los = F.pm[..., 0], F.los[..., 0]
    sR = (pm * v[:, :, None] ** 2).sum((1, 2)) / pm.sum((1, 2))
    sT = (pm * v[:, None, :] ** 2).sum((1, 2)) / pm.sum((1, 2))
    sz = (los * v**2).sum(1) / los.sum(1)
    return sR, sT, sz


def projected_moments(F, R, nz=200):
    """Projection of the intrinsic moments of F.f along the line of sight (THEORY T.5-T.7), at radii R."""
    out = []
    for Ri in R:
        zmax = np.sqrt(max(F.model.r_edge**2 - Ri**2, 0.0))
        t = np.linspace(0, np.arcsinh(zmax / Ri), nz)
        z = Ri * np.sinh(t)
        r = np.sqrt(Ri**2 + z**2)
        mo = F.moments(r)
        w = Ri * np.cosh(t)  # dz = R cosh t dt
        rho, sr2, st2 = mo["rho"], mo["rho_sr2"], mo["rho_st2"]
        th2 = st2 / 2  # one tangential component
        S = np.trapezoid(rho * w, t)
        sR = np.trapezoid((sr2 * Ri**2 / r**2 + th2 * z**2 / r**2) * w, t) / S
        sT = np.trapezoid(th2 * w, t) / S
        sz = np.trapezoid((sr2 * z**2 / r**2 + th2 * Ri**2 / r**2) * w, t) / S
        out.append((sR, sT, sz))
    return np.array(out).T


t0 = time.time()
q = json.load(open("data/interim/NGC6121_fixed_rho.json"))["q"]
b0 = BoundBase(Escaper(q[0], q[1], np.exp(q[3]), np.exp(q[4])))
# M4's anisotropy radius 3 r_h in model units (r_h = 4.645', r0 = e^q[2] arcmin)
RA = 3 * 4.645 / np.exp(q[2])
print(f"base: W0 {q[0]:.2f} g {q[1]:.2f}, r_crit {b0.rc:.1f} r0, ra {RA:.1f} r0 ({time.time() - t0:.0f} s)", flush=True)

# X1 ---------------------------------------------------------------------------------------------------------------
print("\nX1  central zone (r_in, beta_in), outer ra = 3 r_h, alpha = -1")
r = np.array([0.02, 0.05, 3.0, 5.0, 12.0, 20.0])
for r_in, b_in in ((1.0, +0.3), (0.3, -0.3)):
    F = CLForm(b0, ra=RA, alpha=-1.0, r_in=r_in, beta_in=b_in)
    mo = F.moments(r)
    # target: the fixed density of the bound stars plus the unbound tail in the same potential (moments include both)
    m = F.model
    target = m.rho(r) + _rho(-m.pot.phi(r), lambda x: m.A * m.q * tail(x, m.eta, m.E_cut), m.E_cut, True)
    tag = f"X1 r_in={r_in} beta_in={b_in:+.1f}"
    print(f"     beta at r/r0 = {r}: {np.round(mo['beta'], 3)}")
    check(f"{tag}: f >= 0 (min/max of g)", max(-F.g_neg, 0.0), 1e-6)
    check(f"{tag}: inversion residual", F.residual, 1e-2)
    check(f"{tag}: rho from f vs fixed rho, 0.02-20 r0", np.max(np.abs(mo["rho"] / target - 1)), 1e-2)
    check(f"{tag}: isotropic centre |beta(0.02)|", abs(mo["beta"][0]), 0.03)
    # the middle zone only reaches beta_in where r_in << r << ra; at 3-5 r0 expect at least half of it
    check(f"{tag}: middle zone beta(3-5 r0) has the sign of beta_in, |beta| > |beta_in|/2",
          float(np.max(0.5 - mo["beta"][2:4] / b_in)), 0.0)
    # at 12 r0 the isotropic unbound stars are 3% of the density (18% at 20 r0, where they pull beta back to 0)
    check(f"{tag}: beta(12 r0) below beta(5 r0), heading for alpha = -1", float(mo["beta"][4] - mo["beta"][3]), 0.0)
F = CLForm(b0, ra=RA, alpha=-1.0, r_in=0.3, beta_in=0.3, nR=6, n=8, nz=8)
print(f"     r_in 0.3, beta_in +0.3: min/max of g = {F.g_neg:.2f}, inversion residual {F.residual:.1e}")
check("X1 r_in=0.3 beta_in=+0.3 is rejected by positivity (min/max of g < -1e-3)", float(F.g_neg + 1e-3), 0.0)

# X2 ---------------------------------------------------------------------------------------------------------------
print("\nX2  velocity tables against projected intrinsic moments (beta_in = +0.3, r_in = 0.3, 1% black hole, gamma 1.5)")
F = CLForm(b0, parts=((0.01, 0.0),), ra=RA, alpha=-1.0, r_in=0.3, beta_in=0.3, cusp_gamma=1.5)
ii = np.searchsorted(F.R, [0.05, 0.3, 1.0, 3.0, 10.0])
tab = np.array(table_dispersions(F))[:, ii]
pro = projected_moments(F, F.R[ii])
for k, nm in enumerate(("sigma_R^2", "sigma_T^2", "sigma_los^2")):
    print(f"     {nm} at R = {np.round(F.R[ii], 2)}: tables {np.round(tab[k], 4)}, projected {np.round(pro[k], 4)}")
    check(f"X2 {nm}: tables vs projected moments", np.max(np.abs(tab[k] / pro[k] - 1)), 0.02)

# X3 ---------------------------------------------------------------------------------------------------------------
print("\nX3  isotropic models with a 1% black hole and cusp slope gamma")
for gam in (0.75, 1.0, 1.25, 1.5, 1.75):
    F = CLForm(b0, parts=((0.01, 0.0),), cusp_gamma=gam)
    m = F.model
    rj = m.join_k * 0.01 * b0.M_star / b0.sig2
    r = rj * np.array([1e-3, 2e-3])
    slope = -np.diff(np.log(m.rho(r)))[0] / np.log(2)
    mo = F.moments(np.array([1e-3 * rj]))
    jeans = float(mo["sigma_r2"][0] * 1e-3 * rj / (0.01 * b0.M_star))
    print(f"     gamma {gam}: r_join {rj:.3f} r0, cusp mass {m.M_cusp / (0.01 * b0.M_star):.2f} M_bh, slope {slope:.3f}, "
          f"sigma_r^2 r/GM {jeans:.3f} (theory {1 / (1 + gam):.3f}), g_neg {F.g_neg:.1e}")
    check(f"X3 gamma={gam}: density slope", abs(slope - gam), 0.02)
    check(f"X3 gamma={gam}: sigma_r^2 r / G M_bh vs 1/(1+gamma)", abs(jeans * (1 + gam) - 1), 0.03)
    check(f"X3 gamma={gam}: f >= 0", max(-F.g_neg, 0.0), 1e-4)

# X4 ---------------------------------------------------------------------------------------------------------------
print("\nX4  is there an f >= 0? anisotropic zone from 1e-5 r0 to 0.1 r_join (inside the cusp), 1% black hole")
print("     rows gamma, columns beta_in; 'ok' = g >= 0 and residual < 5%; '|' marks theory's limit beta_in = gamma - 1/2")
rj = 0.01 * b0.M_star / b0.sig2
BIN = (-0.5, -0.25, 0.0, 0.25, 0.5)
agree = []
for gam in (0.6, 0.75, 1.0, 1.25, 1.5, 1.75):
    row = []
    for b_in in BIN:
        F = CLForm(b0, parts=((0.01, 0.0),), ra=0.1 * rj, alpha=0.0, r_in=1e-5, beta_in=b_in, cusp_gamma=gam,
                   nR=6, n=8, nz=8)
        ok = F.g_neg > -1e-4 and F.residual < 0.05
        row.append(ok)
        # theory: allowed if b_in < gamma - 1/2; cases within 0.05 of the line are not scored
        if abs(b_in - (gam - 0.5)) > 0.05:
            agree.append(ok == (b_in < gam - 0.5))
    cells = "".join(("  ok " if ok else "  -- ") + ("|" if b < gam - 0.5 <= b + 0.25 else " ") for ok, b in zip(row, BIN))
    print(f"     gamma {gam:4.2f}: {cells}")
print("     beta_in:      " + "".join(f"{b:+5.2f} " for b in BIN))
check("X4 allowed/forbidden agrees with beta_in < gamma - 1/2 (fraction of cases wrong)", 1 - np.mean(agree), 0.0)

# X5 ---------------------------------------------------------------------------------------------------------------
print("\nX5  flexible core density")
s0 = ShapedBase(b0, np.zeros(4))
r = np.geomspace(1e-3, 0.9 * b0.rc, 300)
check("X5 c = 0: bound density unchanged", float(np.max(np.abs(s0.bound(r) / b0.bound(r) - 1))), 1e-12)
check("X5 c = 0: potential unchanged", float(np.max(np.abs(s0.psi - b0.psi))), 1e-12)
c = np.array([0.3, -0.2, 0.25, -0.1])
sb = ShapedBase(b0, c)
lr = np.log(sb.r)
k = (sb.r > 1e-3) & (sb.r < 0.9 * sb.rc)
dpsi = np.gradient(sb.psi, lr)[k] / sb.r[k]
check("X5 Poisson: dpsi/dr = -M/r^2", float(np.max(np.abs(-dpsi * sb.r[k] ** 2 / sb.M[k] - 1))), 2e-3)
mm = sb.mod(np.array([1e-3, 0.02, 6.0, 30.0]))
print(f"     m(r) at 1e-3, 0.02, 6, 30 r0: {np.round(mm, 4)} (inside r_lo: e^c0 = {np.exp(c[0]):.4f}; beyond r_hi: 1)")
check("X5 m = e^c0 inside r_lo and 1 beyond r_hi",
      float(np.max(np.abs(mm - [np.exp(c[0]), np.exp(c[0]), 1, 1]))), 1e-9)
print(f"     mass added by the correction: {sb.dM / b0.M_star:+.4f} of the stars")
# projected excess against a brute-force sum along the line of sight
dr = lambda x: b0.bound(x) * (sb.mod(x) - 1)
R = np.array([0.03, 0.3, 1.0, 3.0])
ex = projected_excess(dr, R, sb.mod.r_hi)
z = np.linspace(0, 5.0, 200001)
bf = np.array([2 * np.trapezoid(dr(np.sqrt(Ri**2 + z**2)), z) for Ri in R])
check("X5 projected excess vs brute force", float(np.max(np.abs(ex - bf) / np.max(np.abs(bf)))), 1e-3)
# full model: correction + black hole + cusp + both zones; the tables' surface density against the target's projection
F = CLForm(sb, parts=((0.01, 0.0),), ra=RA, alpha=-1.0, r_in=0.3, beta_in=0.3, cusp_gamma=1.5)
F0 = CLForm(b0)
R = F.R[(F.R > 0.01) & (F.R < 3.0)]
want = np.interp(R, F0.R, F0.S0) + surface_excess(sb, R, F.model)
got = np.interp(R, F.R, F.S0)
check("X5 full model: f >= 0", max(-F.g_neg, 0.0), 1e-6)
check("X5 full model: surface density = escaper + correction + cusp, 0.01-3 r0", float(np.max(np.abs(got / want - 1))), 0.01)

# X6 ---------------------------------------------------------------------------------------------------------------
print("\nX6  star-count profile with the new freedom")
sys.path.insert(0, "scripts")
from fixed_rho import Counts, surface  # noqa: E402
from gcdf.fastfix import FastEscaper  # noqa: E402

C = Counts.__new__(Counts)
C.x = np.geomspace(0.004, 61, 500)
r0 = np.exp(q[2])
X = np.array([0.02, 0.1, 0.5, 2.0, 10.0])  # arcmin
s_old = C.shape(q)(X)
check("X6 no base/model: profile as before (vs c = 0 base)", float(np.max(np.abs(C.shape(q, base=s0)(X) / s_old - 1))), 1e-12)
s_new = C.shape(q, base=sb, model=F.model)(X)
e = FastEscaper(q[0], q[1], np.exp(q[3]), np.exp(q[4]))
raw = lambda R: surface(e, R / r0) + surface_excess(sb, R / r0, F.model)
want = raw(X) / raw(C.x[:1])
print(f"     counted profile at R = {X}': escaper alone {np.round(s_old, 4)}; with correction + 1% BH cusp {np.round(s_new, 4)}")
# Counts.shape interpolates on a 500-point grid in ln R, hence ~1e-4 differences
check("X6 profile with correction + cusp = escaper + excess (normalised)", float(np.max(np.abs(s_new / want - 1))), 1e-3)

print(f"\n{sum(RES)} PASS / {len(RES) - sum(RES)} FAIL   ({time.time() - t0:.0f} s)")
sys.exit(0 if all(RES) else 1)
