"""Pre-flight checks of scripts/joint_bh.py on the fake cluster with a 1% black hole (seed 20003), before the runs:
P1 determinism and noise of J; P2 smoothness of J along each parameter at the gradient step (0.3 scaled units);
P3 continuity as the black-hole mass -> 0; P4 fine scans of the cusp slope and of beta_in at mu = 1%;
P5 one full maximisation at mu = 0 from two starts: time, evaluations, agreement.
Usage: PYTHONPATH=. .venv/Scripts/python -u scripts/joint_bh_preflight.py
"""
import os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fixed_rho_mocks as M  # noqa: E402
from joint_bh import Joint, NAMES, SC  # noqa: E402

t0 = time.time()
S = M.Setup()
mk, Rh, sh = S.draw(0.01, 20003)
jt = Joint(S, mk, Rh)
th = jt.theta0()
print(f"setup and counts-only density {time.time() - t0:.0f} s; q0 {np.round(jt.q0, 3)}", flush=True)

ONLY5 = "--p5" in sys.argv
if ONLY5:
    J0 = jt.J(th, 0.01)
if not ONLY5:  # P1-P4 passed on 2026-12-17 (logs/M4_joint_bh_preflight_p1-4.log)
    print("\nP1 determinism: J at the start three times")
    t = time.time()
    v = [jt.J(th, 0.0) for _ in range(3)]
    print(f"   {np.round(v, 4)}  spread {np.ptp(v):.4f}; {(time.time() - t) / 3:.1f} s per evaluation", flush=True)

    print("\nP2 J along each parameter at mu = 1%: steps of 0.1, 0.2, 0.3 scaled units; second differences show noise")
    J0 = jt.J(th, 0.01)
    for i, nm in enumerate(NAMES):
        d = []
        for s in (-0.3, -0.2, -0.1, 0.1, 0.2, 0.3):
            x = th.copy()
            x[i] += s * SC[i]
            d.append(jt.J(x, 0.01) - J0)
        d = np.array(d)
        # fit a parabola through the 7 points (with 0) and report the scatter about it
        ss = np.array([-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3])
        yy = np.r_[d[:3], 0, d[3:]]
        c = np.polyfit(ss, yy, 2)
        res = yy - np.polyval(c, ss)
        print(f"   {nm:8s} dJ {np.round(d, 3)}  slope {c[1]:+.3f} curv {2 * c[0]:+.3f} scatter {res.std():.4f}", flush=True)

    print("\nP3 continuity in the black-hole mass (default cusp)")
    J00 = jt.J(th, 0.0)
    for mu in (0.0, 1e-5, 1e-4, 1e-3, 0.0025, 0.005, 0.01):
        tot, p = jt.J(th, mu, full=True)
        print(f"   mu {mu:.0e}: J - J(0) = {tot - J00:+.4f}  (velocities {p['vel']:.2f}, HST {p['hst']:.2f}, penalty {p['pen']:.2f},"
              f" density mismatch {p['mismatch']:.4f}, min/max f {p['g_neg']:.1e})", flush=True)

    print("\nP4 scans at mu = 1%")
    for i, grid in ((NAMES.index("gamma"), np.linspace(0.6, 1.75, 12)), (NAMES.index("beta_in"), np.linspace(-0.5, 0.5, 11))):
        out = []
        x = th.copy()
        if NAMES[i] == "beta_in":
            x[NAMES.index("lnr_in")] = np.log(0.5)
        for gv in grid:
            x[i] = gv
            tot, p = jt.J(x, 0.01, full=True)
            out.append((gv, tot - J0, p.get("pen", 0)))
        print(f"   {NAMES[i]}: " + " ".join(f"{a:.2f}:{b:+.2f}{'*' if c > 0 else ''}" for a, b, c in out) + "   (* = penalised, no f >= 0)", flush=True)

print("\nP5 Newton maximisation: curvature matrix once, then mu = 1e-5 from two starts and mu = 1% from the best")
t = time.time()
H = jt.hessian(th, 0.005)
print(f"   curvature matrix {time.time() - t:.0f} s ({jt.nm} models built so far); diagonal {np.round(np.diag(H), 2)}", flush=True)
w = np.linalg.eigvalsh(0.5 * (H + H.T))
print(f"   eigenvalues {np.round(w, 2)}", flush=True)
best = None
for nm, st, mu in (("default", th, 1e-5), ("alternative", jt.alternative(th, 1e-5), 1e-5), ("from best, mu 1%", None, 0.01)):
    t = time.time()
    st = best if st is None else st
    v, x, ne, it, pr = jt.maximise(st, mu, H.copy())
    if mu == 1e-5 and (best is None or v > vb):
        best, vb = x, v
    print(f"   {nm} (mu {mu}): J {v:.3f} (start {jt.J(st, mu):.3f}), {ne} evaluations, {it} iterations, predicted remaining gain {pr:.3f}, {time.time() - t:.0f} s", flush=True)
    print(f"      theta {dict(zip(NAMES, np.round(x, 3).tolist()))}", flush=True)
print(f"\ntotal {time.time() - t0:.0f} s")
