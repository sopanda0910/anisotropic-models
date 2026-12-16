"""Phase 1 validation of the gcdf engine against analytic results and Binney's §3.2.

Run:  .venv/Scripts/python tests/validate_binney.py
Writes figures to figures/validation/ and prints a PASS/FAIL table (also saved to
figures/validation/results.txt). Units G = M = a (or b) = 1.
"""
import os
import sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from gcdf.potential import SphericalPotential, hernquist, plummer
from gcdf.df import DF, h_isotropic, h_const_beta, h_cuddeford_louis
from gcdf.moments import moments
from gcdf.project import project
from gcdf import inversion

FIG = os.path.join(ROOT, "figures", "validation")
os.makedirs(FIG, exist_ok=True)
RESULTS = []


def check(name, err, tol):
    """Record one test and print PASS or FAIL: it passes if err is finite and within tol."""
    ok = bool(np.isfinite(err) and err < tol)
    RESULTS.append((name, err, tol, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:62s} max rel err = {err:.2e} (tol {tol:.0e})", flush=True)
    return ok


def relerr(a, b):
    return float(np.max(np.abs(a / b - 1)))


# ------------------------------------------------------------------ analytic DFs (G=M=a=1)
def f_hernquist_iso(E):
    """Hernquist (1990) eq 17."""
    q = np.sqrt(np.clip(-np.asarray(E), 0, 1 - 1e-15))
    pre = 1 / (np.sqrt(2) * (2 * np.pi) ** 3 * (1 - q * q) ** 2.5)
    return pre * (3 * np.arcsin(q) + q * np.sqrt(1 - q * q) * (1 - 2 * q * q) * (8 * q**4 - 8 * q * q - 3))


def f1_hernquist_beta_half(E):
    """Binney (3.41) with G=M=a=1: f1 = 3 E^2 / (4 pi^3)."""
    return 3 * np.asarray(E) ** 2 / (4 * np.pi**3)


def f1_hernquist_beta_mhalf_ours(E):
    """Our derivation for beta=-1/2: f1 = (1/2pi^2) d^2(rho/r)/dPhi^2
    = psi^3 (10 - 10 psi + 3 psi^2) / (2 pi^3 (1-psi)^4), psi = -E."""
    p = -np.asarray(E)
    return p**3 * (10 - 10 * p + 3 * p * p) / (2 * np.pi**3 * (1 - p) ** 4)


def f1_hernquist_beta_mhalf_binney(E):
    """Binney (3.43) as printed: (-Phi)^3 (5 + 5 Phi + 3 Phi^2) / (pi^3 (1+Phi)^4)."""
    P = np.asarray(E)
    return (-P) ** 3 * (5 + 5 * P + 3 * P * P) / (np.pi**3 * (1 + P) ** 4)


def f_plummer_iso(E):
    return 24 * np.sqrt(2) / (7 * np.pi**3) * np.clip(-np.asarray(E), 0, None) ** 3.5


# ------------------------------------------------------------------ set-up
rhoH, phiH, mH = hernquist()
potH = SphericalPotential.from_functions(phiH, mH, rmin=1e-6, rmax=1e6, n=6000)
rhoP, phiP, mP = plummer()
potP = SphericalPotential.from_functions(phiP, mP, rmin=1e-6, rmax=1e6, n=6000)
r_test = np.geomspace(1e-2, 1e2, 25)


def jeans_iso(rho, mass, r):
    """Isotropic Jeans: rho sigma^2 = int_r^inf rho M / r'^2 dr'."""
    from scipy.integrate import quad
    return np.array([quad(lambda x: rho(x) * mass(x) / x**2, ri, np.inf, limit=400)[0] for ri in r])


# T1: moments of analytic isotropic DFs reproduce rho and isotropic Jeans sigma^2
for lab, f, rho, mass, pot in [("Hernquist", f_hernquist_iso, rhoH, mH, potH),
                               ("Plummer", f_plummer_iso, rhoP, mP, potP)]:
    mom = moments(DF(f, h_isotropic()), pot, r_test)
    check(f"T1 {lab} isotropic: rho from analytic DF", relerr(mom["rho"], rho(r_test)), 2e-3)
    check(f"T1 {lab} isotropic: rho sigma_r^2 vs Jeans", relerr(mom["rho_sr2"], jeans_iso(rho, mass, r_test)), 3e-3)
    check(f"T1 {lab} isotropic: beta = 0", float(np.max(np.abs(mom["beta"]))) + 1e-16, 2e-3)

# T2: Binney (3.41), beta = 1/2
mom = moments(DF(f1_hernquist_beta_half, h_const_beta(0.5)), potH, r_test, neta=128)
check("T2 Hernquist beta=1/2 (Binney 3.41): rho", relerr(mom["rho"], rhoH(r_test)), 3e-3)
check("T2 Hernquist beta=1/2: beta(r) = 0.5", float(np.max(np.abs(mom["beta"] - 0.5))) + 1e-16, 3e-3)

# T3: beta = -1/2 : which f1 is right, ours or (3.43) as printed?
mo = moments(DF(f1_hernquist_beta_mhalf_ours, h_const_beta(-0.5)), potH, r_test)
mb = moments(DF(f1_hernquist_beta_mhalf_binney, h_const_beta(-0.5)), potH, r_test)
check("T3 Hernquist beta=-1/2, OUR f1: rho", relerr(mo["rho"], rhoH(r_test)), 3e-3)
check("T3 Hernquist beta=-1/2: beta(r) = -0.5", float(np.max(np.abs(mo["beta"] + 0.5))) + 1e-16, 3e-3)
err_binney = relerr(mb["rho"], rhoH(r_test))
print(f"INFO  T3 Binney (3.43) as printed reproduces rho to max rel err {err_binney:.2e}")
RESULTS.append(("T3 info: Binney (3.43) as printed, rho rel err", err_binney, np.nan, None))

# T4: numerical Eddington inversion vs Hernquist analytic DF
fE = inversion.eddington(rhoH, potH)
Et = -np.linspace(0.02, 0.98, 40)
check("T4 Eddington inversion, Hernquist", relerr(fE(Et), f_hernquist_iso(Et)), 1e-2)

# T5: general Volterra inversion for constant beta (= Binney's Abel eq 3.39)
for beta, fref in [(0.0, f_hernquist_iso), (0.5, f1_hernquist_beta_half), (-0.5, f1_hernquist_beta_mhalf_ours)]:
    f1 = inversion.volterra(rhoH, potH, h_const_beta(beta), f_ref=fE)
    check(f"T5 Volterra inversion, Hernquist beta={beta:+.1f}", relerr(f1(Et), fref(Et)), 2e-2)

# ------------------------------------------------------------------ Figure 3.7 reproduction
R = np.geomspace(0.01, 10, 40)
rg = np.geomspace(1e-4, 1e4, 300)
fig, ax = plt.subplots(figsize=(5.8, 4.4))
sig_center = {}
for beta, f1, ls in [(0.5, f1_hernquist_beta_half, "-"), (0.0, f_hernquist_iso, "--"),
                     (-0.5, f1_hernquist_beta_mhalf_ours, ":")]:
    m = moments(DF(f1, h_const_beta(beta)), potH, rg, neta=96)
    p = project(rg, m["rho"], m["rho_sr2"], np.full_like(rg, beta), R)
    ax.semilogx(R, p["sig_los"], ls, label=fr"$\beta={beta:+.1f}$")
    sig_center[beta] = p["sig_los"][0]
ax.set_xlabel("projected radius $R/a$ ($a$: Hernquist scale radius)")
ax.set_ylabel(r"line-of-sight dispersion $\sigma_{\rm los}/(GM/a)^{1/2}$")
ax.set_ylim(0, 0.5)
ax.set_title(r"Hernquist models of constant $\beta$ (cf. Binney Fig. 3.7)")
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig3.7_hernquist_sigma_los.png"), dpi=150)
# values read off Binney Fig 3.7 at R/a = 0.01: ~0.445, ~0.25, ~0.185
for beta, ref in [(0.5, 0.445), (0.0, 0.25), (-0.5, 0.185)]:
    check(f"T6 Fig 3.7 sigma_los(R=0.01a), beta={beta:+.1f} vs read-off {ref}",
          abs(sig_center[beta] / ref - 1), 5e-2)

# ------------------------------------------------------------------ Cuddeford-Louis Plummer (Fig 3.11)
fig, ax = plt.subplots(figsize=(5.8, 4.4))
rb = np.linspace(0.05, 10, 60)
beta10 = {}
for alpha, ls in [(0.0, "-"), (1.0, ":"), (-1.0, "--")]:
    h = h_cuddeford_louis(1.0, alpha)
    f1 = inversion.volterra(rhoP, potP, h)
    m = moments(DF(f1, h), potP, rb)
    check(f"T7 Cuddeford-Louis Plummer alpha={alpha:+.0f}: rho recovered", relerr(m["rho"], rhoP(rb)), 1e-2)
    ax.plot(rb, m["beta"], ls, label=fr"$\alpha={alpha:+.0f}$")
    beta10[alpha] = m["beta"][-1]
    if np.min(f1.values) < 0:
        print(f"WARN  alpha={alpha}: f1 has negative values (min {np.min(f1.values):.2e})")
ax.set_xlabel("radius in space $r/b$ ($b$: Plummer scale radius)")
ax.set_ylabel(r"anisotropy $\beta$  (> 0 radial, < 0 tangential)")
ax.set_title("Cuddeford–Louis Plummer models (cf. Binney Fig. 3.11)")
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig3.11_cuddeford_louis_beta.png"), dpi=150)
# Read off Fig 3.11: +0.53 (alpha=1), -0.32 (alpha=-1) at r = 10b. The figure's caption
# defines its plotted quantity as beta' = 1 - <vt^2>/<vt^2/2 + vr^2> = beta/(2 - beta), NOT the
# standard beta = 1 - sigma_t^2/(2 sigma_r^2). Compare like with like (see THEORY §7.4 note).
bp = {a: b / (2 - b) for a, b in beta10.items()}
print(f"INFO  standard beta(10b): alpha=+1 -> {beta10[1.0]:.3f}, alpha=-1 -> {beta10[-1.0]:.3f}")
check("T8 Fig 3.11 beta'(10b)=beta/(2-beta), alpha=+1 vs read-off 0.53", abs(bp[1.0] - 0.53) / 0.53, 3e-2)
check("T8 Fig 3.11 beta'(10b)=beta/(2-beta), alpha=-1 vs read-off -0.32", abs(bp[-1.0] + 0.32) / 0.32, 3e-2)

with open(os.path.join(FIG, "results.txt"), "w") as fh:
    for name, err, tol, ok in RESULTS:
        tag = "INFO" if ok is None else ("PASS" if ok else "FAIL")
        fh.write(f"{tag}\t{name}\t{err:.3e}\t{tol}\n")
print(f"\n{sum(1 for *_, ok in RESULTS if ok)} passed, {sum(1 for *_, ok in RESULTS if ok is False)} failed")
