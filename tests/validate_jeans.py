"""Validation of the fast Jeans model (gcdf/jeans.py).

J1  Isotropic Plummer sphere (G = M = a = 1): sigma_r^2 = 1 / (6 sqrt(1 + r^2)) and the projected dispersion
    sigma_p^2 = 3 pi / (64 sqrt(1 + R^2)) (Dejonghe 1987). Tests the Jeans integral and the projection matrices.
J2  Osipkov-Merritt Plummer, r_a = 1: Jeans solution with the analytic beta profile against the closed form for
    rho sigma_r^2 (a Plummer sphere with OM anisotropy: rho sigma_r^2 (1 + r^2/r_a^2) = int_r^inf rho' M(r')/r'^2 (1 +
    r'^2/r_a^2) dr', evaluated by brute force quadrature) and the three projected dispersions against direct
    line-of-sight sums.
J3  Distribution-function model with M4's density, a 1% black hole with its cusp, a radial inner zone and tangential
    outer anisotropy (gcdf.clcore.CLForm): the Jeans equation fed with that model's own density, mass and beta must give
    its sigma_r^2 (computed from f), and the projected moments must equal those of its velocity tables.
J4  Speed: one call of JeansGrid.solve with the default grids.

Usage: PYTHONPATH=. .venv/Scripts/python tests/validate_jeans.py
"""

import sys
import json
import time
import warnings
import numpy as np

sys.path.insert(0, ".")
warnings.filterwarnings("ignore")
from gcdf.jeans import JeansGrid  # noqa: E402

RES = []


def check(name, val, tol):
    """Record one test and print PASS or FAIL: it passes if val is finite and within tol."""
    ok = bool(np.isfinite(val) and val <= tol)
    RES.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {val:.3g} (tol {tol:g})", flush=True)


def los_sum(x, nu, sr2, beta, R, n=4000):
    """Brute-force projection of nu, nu sigma_r^2 along the line of sight at R: returns (Sigma, s_los, s_R, s_T)."""
    t = np.linspace(0, np.arccosh(x[-1] / R), n)
    r = R * np.cosh(t)
    w = R * np.cosh(t)
    lx = np.log(x)
    g = lambda y: np.exp(np.interp(np.log(r), lx, np.log(np.maximum(y, 1e-300))))
    n_, p, b = g(nu), g(nu * sr2), np.interp(np.log(r), lx, beta)
    S = np.trapezoid(n_ * w, t)
    q = R * R / (r * r)
    return (2 * S, np.trapezoid((1 - b * q) * p * w, t) / S, np.trapezoid((1 - b + b * q) * p * w, t) / S,
            np.trapezoid((1 - b) * p * w, t) / S)


# J1 ---------------------------------------------------------------------------------------------------------------
print("J1  isotropic Plummer sphere")
xr = np.geomspace(1e-4, 1e3, 600)
nu_p = (1 + xr**2) ** -2.5
J = JeansGrid(xr, nu_p)
x = J.x
m_p = x**3 / (1 + x * x) ** 1.5
M = J.moments(nu_p_g := (1 + x * x) ** -2.5 * 3 / (4 * np.pi), m_p, np.zeros_like(x))
sel = (x > 1e-3) & (x < 30)
check("J1 sigma_r^2 vs 1/(6 sqrt(1+r^2)), 1e-3 < r < 30", np.max(np.abs(M["s_r"][sel] * 6 * np.sqrt(1 + x[sel] ** 2) - 1)), 2e-3)
selR = (J.R > 2e-3) & (J.R < 30)
exact = 3 * np.pi / (64 * np.sqrt(1 + J.R[selR] ** 2))
for k in ("s_los", "s_R", "s_T"):
    check(f"J1 projected {k} vs 3 pi / (64 sqrt(1+R^2)), 2e-3 < R < 30", np.max(np.abs(M[k][selR] / exact - 1)), 2e-3)
check("J1 Sigma vs 1/(pi (1+R^2)^2)", np.max(np.abs(M["Sig"][selR] * np.pi * (1 + J.R[selR] ** 2) ** 2 - 1)), 2e-3)

# J2 ---------------------------------------------------------------------------------------------------------------
print("\nJ2  Osipkov-Merritt Plummer sphere, r_a = 1 (beta = r^2 / (1 + r^2))")
beta = x * x / (1 + x * x)
M2 = J.solve(np.zeros(J.K), 0.0, 1.0, 0.0, n=2.0)  # Baes-van Hese with beta0 = 0, beta_inf = 1, x_a = 1, n = 2 is OM
check("J2 solve() beta equals the OM profile", np.max(np.abs(M2["beta"] - beta)), 1e-12)
# direct quadrature of rho sigma_r^2 (1 + r^2) = int_r rho M / r^2 (1 + r^2) dr (G = M = 1, but nu normalised to 1)
nu_n = M2["nu"]
mm = M2["m"]
for r1 in (0.01, 0.3, 1.0, 3.0):
    s = np.geomspace(r1, x[-1], 20001)
    nus = np.exp(np.interp(np.log(s), np.log(x), np.log(nu_n)))
    ms = np.interp(np.log(s), np.log(x), mm)
    val = np.trapezoid(nus * ms / s**2 * (1 + s * s), s) / (1 + r1 * r1)
    i = np.argmin(np.abs(x - r1))
    check(f"J2 nu sigma_r^2 at r = {r1}", abs(np.interp(np.log(r1), np.log(x), nu_n * M2["s_r"]) / val - 1), 3e-3)
for R in (0.01, 0.3, 1.0, 3.0):
    ref = los_sum(x, nu_n, M2["s_r"], M2["beta"], R)
    j = np.interp(np.log(R), J.lR, np.arange(len(J.R)))
    got = [np.exp(np.interp(j, np.arange(len(J.R)), np.log(M2[k]))) for k in ("Sig", "s_los", "s_R", "s_T")]
    check(f"J2 projected (Sigma, los, R, T) at R = {R}", np.max(np.abs(np.array(got) / np.array(ref) - 1)), 3e-3)

# J3 ---------------------------------------------------------------------------------------------------------------
print("\nJ3  distribution-function model: M4 density, 1% black hole + cusp, beta_in = +0.2 inside r_in = 1, alpha = -1")
t0 = time.time()
from gcdf.clcore import CLForm, BoundBase  # noqa: E402
from gcdf.escapers import Escaper  # noqa: E402

q = json.load(open("data/interim/NGC6121_fixed_rho.json"))["q"]
b0 = BoundBase(Escaper(q[0], q[1], np.exp(q[3]), np.exp(q[4])))
RA = 3 * 4.645 / np.exp(q[2])
F = CLForm(b0, parts=((0.01, 0.0),), ra=RA, alpha=-1.0, r_in=1.0, beta_in=0.2)
rr = np.geomspace(1e-4, F.model.r_edge * 0.999, 300)
mo = F.moments(rr)
print(f"     model and moments {time.time() - t0:.0f} s")
J3 = JeansGrid(rr, mo["rho"])
xx = J3.x
mi = lambda y: np.exp(np.interp(np.log(xx), np.log(rr), np.log(np.maximum(y, 1e-300))))
nu3 = mi(mo["rho"])
b3 = np.interp(np.log(xx), np.log(rr), mo["beta"])
M3 = J3.moments(nu3, F.model.pot.mass(xx), b3)
sr_f = mi(mo["rho_sr2"]) / nu3
sel = (xx > 1e-3) & (xx < 0.3 * F.model.r_edge)
err = np.abs(M3["s_r"][sel] / sr_f[sel] - 1)
print(f"     sigma_r^2 Jeans / f - 1 at r = 0.001, 0.01, 0.1, 1, 10 r0: "
      f"{np.round(np.interp(np.log([1e-3, 1e-2, 0.1, 1, 10]), np.log(xx[sel]), M3['s_r'][sel] / sr_f[sel] - 1), 4)}")
check("J3 sigma_r^2 from Jeans vs from f, 1e-3 r0 to 0.3 r_edge", float(err.max()), 1e-2)
# projected moments against the velocity tables of the same model
sys.path.insert(0, "tests")
h = F.n // 2
dv = 2 * F.V / F.n
v = (np.arange(h) + 0.5)[None, :] * dv[:, None]
pm, los = F.pm[..., 0], F.los[..., 0]
tab = dict(s_R=(pm * v[:, :, None] ** 2).sum((1, 2)) / pm.sum((1, 2)),
           s_T=(pm * v[:, None, :] ** 2).sum((1, 2)) / pm.sum((1, 2)),
           s_los=(los * v**2).sum(1) / los.sum(1))
Rt = np.array([0.03, 0.3, 1.0, 3.0, 10.0])
it = np.searchsorted(F.R, Rt)
for k in ("s_R", "s_T", "s_los"):
    got = np.exp(np.interp(np.log(F.R[it]), J3.lR, np.log(M3[k])))
    print(f"     {k} at R = {np.round(F.R[it], 2)}: tables {np.round(tab[k][it], 4)}, Jeans {np.round(got, 4)}")
    check(f"J3 projected {k}: Jeans vs velocity tables", float(np.max(np.abs(got / tab[k][it] - 1))), 2e-2)

# J5 ---------------------------------------------------------------------------------------------------------------
print("\nJ5  stellar cusp around the black hole (T.53)")
d5 = np.load("data/interim/jeans_real.npz")
J5 = JeansGrid(d5["ref_r"], d5["ref_rho"])
c0 = np.zeros(J5.K)
for gc in (0.75, 1.25, 1.75):
    m5 = J5.solve(c0, 0.0, 0.0, 0.0, mu=0.01, gc=gc, k=1.0)
    xj = 0.01 / J5.s0
    xs = np.array([1e-3, 1e-2]) * xj
    sl = -np.diff(np.interp(np.log(xs), J5.lx, np.log(m5["nu"])))[0] / np.log(10)
    check(f"J5 gc = {gc}: density slope inside x_j/100 = {sl:.3f}", abs(sl - gc), 0.02)
a = J5.solve(c0, -0.2, -0.5, np.log(10.0), mu=0.0)
b = J5.solve(c0, -0.2, -0.5, np.log(10.0), mu=1e-7, gc=1.75)
check("J5 continuity: mu = 1e-7 vs 0, max relative change of projected sigma_los^2 at R > 0.01'",
      float(np.max(np.abs(b["s_los"] / a["s_los"] - 1)[J5.R > 0.01])), 1e-4)
# isotropic Kepler cusp: sigma_r^2 r / (G M_bh) -> 1/(1 + gc) deep inside the influence radius
m5 = J5.solve(c0, 0.0, 0.0, 0.0, mu=0.01, gc=1.25, k=1.0)
xi = 1e-3 * 0.01 / J5.s0
val = np.interp(np.log(xi), J5.lx, m5["s_r"] * J5.x / 0.01)
check(f"J5 Kepler-cusp Jeans: sigma_r^2 r / (G M_bh) = {val:.4f} vs 1/(1+gc) = {1 / 2.25:.4f}", abs(val * 2.25 - 1), 0.02)

# J4 ---------------------------------------------------------------------------------------------------------------
print("\nJ4  speed")
d = np.load("data/interim/jeans_real.npz")
JG = JeansGrid(d["ref_r"], d["ref_rho"])
c = np.full(JG.K, 0.1)
JG.solve(c, -0.2, -1.0, np.log(5.0), mu=0.01, mu_d=0.02, a_d=0.5)
t0 = time.perf_counter()
for _ in range(200):
    JG.solve(c, -0.2, -1.0, np.log(5.0), mu=0.01, mu_d=0.02, a_d=0.5)
dt = (time.perf_counter() - t0) / 200
check("J4 one Jeans model [ms]", dt * 1e3, 5.0)

print(f"\n{sum(RES)}/{len(RES)} passed")
