"""Validation of multi-mass models (gcdf.multimass) against LIMEPY (Gieles & Zocchi 2015).

M1  one component = single-mass King (r_t)
M2  two components, isotropic: r_t, alpha_j, component density shapes, <v^2>_j vs LIMEPY
M3  five components, strongly segregated (heavy W0/s_j^2 ~ 23): same checks, looser tolerance
M4  two components, Michie anisotropy (r_a,j = r_a mu_j^eta): r_t, beta_j(r) vs LIMEPY
M5  mass fractions converge to the targets; heavier components are colder and more
    concentrated (monotonic central <v^2> and r_h with mass)
M6  present-day mass function: total mass fractions sane, bins ordered

Run: PYTHONPATH=. .venv/Scripts/python tests/validate_multimass.py
"""
import os
import sys
import warnings
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")
from gcdf.compat import limepy_model
from gcdf.df import f1_lowered_isothermal, h_isotropic
from gcdf.selfconsistent import solve_mode2
from gcdf.multimass import solve_multimass
from gcdf.massfunction import present_day_mf

FIG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures", "multimass")
os.makedirs(FIG, exist_ok=True)
RESULTS = []


def check(name, err, tol):
    """Record one test and print PASS or FAIL: it passes if err is finite and within tol."""
    ok = bool(np.isfinite(err) and err <= tol)
    RESULTS.append((name, err, tol, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:70s} err = {err:.2e} (tol {tol:.0e})", flush=True)


def compare(tag, mj, Mj, W0, ra=None, tol_rt=1e-3, tol_rho=2e-3, tol_v2=2e-3, tol_alpha=2e-3):
    """Check our multi-mass model against LIMEPY for the same masses mj, mass fractions Mj and W0.

    Compares the truncation radius, the component normalisations, density shapes, mean square
    velocities and, for anisotropic models (ra given), the anisotropy profiles. Returns our model.
    """
    kw = {} if ra is None else dict(ra=ra)
    lp = limepy_model(W0, 1, mj=mj, Mj=Mj, **kw)
    mm = solve_multimass(np.array(mj), np.array(Mj), W0, ra=ra, x_max=14.0)
    check(f"{tag}: r_t vs LIMEPY ({float(lp.rt):.4g})", abs(mm.r_t / float(lp.rt) - 1), tol_rt)
    check(f"{tag}: alpha_j vs LIMEPY (max rel, alpha_j > 1e-3)",
          float(np.max(np.abs(mm.alpha / lp.alpha - 1)[lp.alpha > 1e-3])), tol_alpha)
    sel = (lp.r > 0.05) & (lp.r < 0.5 * float(lp.rt))
    e_rho, e_v2, e_b = 0.0, 0.0, 0.0
    for j in range(len(mj)):
        a = lp.rhoj[j][sel] / lp.rhoj[j][0]
        b = np.interp(np.log(lp.r[sel]), np.log(mm.r), mm.rho_j[j]) / mm.rho_j[j][0]
        e_rho = max(e_rho, float(np.max(np.abs(b / a - 1))))
        rr = lp.r[sel][::3]
        mo = mm.component(j).moments(rr)
        e_v2 = max(e_v2, float(np.max(np.abs((mo["sigma_r2"] + mo["sigma_t2"]) / lp.v2j[j][sel][::3] - 1))))
        if ra is not None:
            e_b = max(e_b, float(np.max(np.abs(mo["beta"] - lp.betaj[j][sel][::3]))))
    check(f"{tag}: component density shapes rho_j/rho_j(0) (max rel, all j)", e_rho, tol_rho)
    check(f"{tag}: component <v^2>_j (max rel, all j)", e_v2, tol_v2)
    if ra is not None:
        check(f"{tag}: component beta_j(r) (max abs, all j)", e_b, 1e-2)
    return mm


m1 = solve_multimass(np.array([1.0]), np.array([1.0]), 5)
k5 = solve_mode2(f1_lowered_isothermal(1), h_isotropic(), 5)
check("M1 one component = single-mass King (r_t)", abs(m1.r_t / k5.r_t - 1), 1e-4)
compare("M2 2 comp (0.5, 1.0), W0=5", [0.5, 1.0], [1.0, 1.0], 5)
m3 = compare("M3 5 comp, segregated, W0=6", [0.15, 0.35, 0.6, 0.8, 1.2], [2.5, 3.0, 2.5, 1.5, 0.3], 6,
             tol_rt=5e-3, tol_rho=2e-2, tol_v2=5e-3, tol_alpha=1e-2)
compare("M4 2 comp, Michie ra=8 (eta=0), W0=5", [0.5, 1.0], [1.0, 1.0], 5, ra=8.0, tol_rt=2e-3)
frac = m3.Mj / m3.Mj.sum()
tgt = m3.Mj_target / m3.Mj_target.sum()
check("M5 mass fractions match targets (max abs)", float(np.max(np.abs(frac - tgt))), 1e-4)
v2c = np.array([m3.component(j).moments(np.array([0.1]))["sigma_r2"][0] for j in range(5)])
rh = np.array([m3.component(j).r_half for j in range(5)])
check("M5 heavier components colder at the centre (monotonic <v_r^2>)", float(np.max(np.diff(v2c))) if np.all(np.diff(v2c) < 0) else 1.0, 0.0)
check("M5 heavier components more concentrated (monotonic r_h)", 0.0 if np.all(np.diff(rh) < 0) else 1.0, 0.0)
mj, Mj, kind = present_day_mf()
fwd = Mj[[k == "WD" for k in kind]].sum() / Mj.sum()
check(f"M6 PDMF: white-dwarf mass fraction {fwd:.2f} in [0.15, 0.5]", 0.0 if 0.15 <= fwd <= 0.5 else 1.0, 0.0)
check("M6 PDMF: MS bin masses increasing", 0.0 if np.all(np.diff(mj[[k == 'MS' for k in kind]]) > 0) else 1.0, 0.0)

with open(os.path.join(FIG, "results.txt"), "w", encoding="utf-8") as fh:
    for name, err, tol, ok in RESULTS:
        fh.write(f"{'PASS' if ok else 'FAIL'}\t{name}\t{err:.3e}\t{tol}\n")
print(f"\n{sum(1 for *_, ok in RESULTS if ok)} passed, {sum(1 for *_, ok in RESULTS if not ok)} failed")
