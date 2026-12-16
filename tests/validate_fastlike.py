"""Compiled likelihood kernels and analytic gradients (gcdf/fastlike.py) against the NumPy
reference in gcdf/likelihood.py. Synthetic stars only (no data files needed); ~1 minute.

  PYTHONPATH=. .venv/Scripts/python tests/validate_fastlike.py
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gcdf import likelihood as LK
from gcdf.df import f1_lowered_isothermal, h_isotropic, h_michie
from gcdf.selfconsistent import solve_mode2
from gcdf.vdf import vdf_table

n_ok = n_bad = 0


def check(name, value, tol):
    """Print PASS if |value| <= tol, else FAIL, and count it."""
    global n_ok, n_bad
    ok = abs(value) <= tol
    n_ok, n_bad = n_ok + ok, n_bad + (not ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {value:.2e} (tol {tol:.0e})", flush=True)


def synthetic(rng, r_t):
    """Stars with a wide range of errors (smaller than a velocity cell to larger than the
    dispersion), correlations, field stars and a few stars beyond the model's edge. r0 = 1."""
    def cov(N):
        s1, s2 = np.exp(rng.uniform(np.log(0.01), np.log(0.8), (2, N)))
        return np.stack([s1**2, rng.uniform(-0.8, 0.8, N) * s1 * s2, s2**2], 1)
    sets = {}
    N = 3000
    th = rng.uniform(-np.pi, np.pi, N)
    R = np.exp(rng.uniform(np.log(0.002 * r_t), np.log(1.05 * r_t), N))
    pos = dict(Rmin=0.1 * r_t, Rmax=1.05 * r_t, R_lo=np.geomspace(0.05, 1, 20)[:-1] * r_t,
               R_hi=np.geomspace(0.05, 1, 20)[1:] * r_t, c=np.linspace(0.5, 1, 19))
    fld = dict(m=np.array([[2.0, -1.0], [4.0, 3.0]]), T=np.array([[[1, 0.2], [0.2, 2]], [[9, -1], [-1, 6.0]]]),
               W=rng.dirichlet([1, 1], N))
    u = rng.normal(0, 0.5, (N, 2)) + (rng.random(N) < 0.5)[:, None] * rng.normal(3, 2, (N, 2))
    sets["gaia"] = dict(R=R, u=u, C=cov(N), Cxy=cov(N), logLf=None, cell=np.zeros(N, int), n_cell=1,
                        kind="pm", theta=th, field=fld, pos=pos)
    N = 1000
    sets["hst"] = dict(R=np.exp(rng.uniform(np.log(5e-4 * r_t), np.log(0.2 * r_t), N)), C=cov(N),
                       u=rng.normal(0, 0.6, (N, 2)), logLf=np.full(N, -4.0), cell=rng.integers(0, 3, N),
                       n_cell=3, kind="pm")
    sets["los"] = dict(R=np.exp(rng.uniform(np.log(0.01 * r_t), np.log(1.02 * r_t), N)), u=rng.normal(0, 6, N),
                       C=np.exp(rng.uniform(-2, 2, N)), logLf=None, vfield=40.0, cell=rng.integers(0, 2, N),
                       n_cell=2, kind="los", src=np.where(rng.random(N) < 0.2, "G4", "BM"))
    return LK.StarData(sets, dict(D=2.0, eD=0.05))


rng = np.random.default_rng(1)
check("numba backend available (0 = yes)", float(LK.BACKEND != "fast"), 0)
for lab, h in (("King", h_isotropic()), ("Michie", h_michie(3.0))):
    m = solve_mode2(f1_lowered_isothermal(1.0), h, 6.0)
    T = vdf_table(m, nR=60, n=30, keep3=False)
    # octant symmetry: a shifted (odd-n) grid uses the full cube; compare the dispersions
    To = vdf_table(m, R=T.R[::15], n=31, keep3=False)
    for q in ("sR2", "sT2", "sz2"):
        check(f"{lab}: {q}, octant (n = 30) vs full cube (n = 31)",
              np.max(np.abs(T.mom[q][::15] / To.mom[q] - 1)), 2e-3)
    D = synthetic(rng, m.r_t)
    v0, d = 5.0, 2.1
    errs = (dict(s_gaia=1.3, s_hst=0.9, s_los=1.2, dv_los=0.3),
            dict(s_gaia=1.3, s_hst=0.9, s_los=1.2, dv_los=0.3, s_los_g4=3.0, f_out_los=0.02, c_gaia=0.7, R_gaia=4.0))
    for i, e in enumerate(errs):
        tot = {}
        for b in ("numpy", "fast"):
            LK.BACKEND = b
            ps = {}
            tot[b] = (LK.loglike(T, D, 1.0, v0, d, e, per_star=ps), ps)
        tag = f"{lab}, error model {i + 1}"
        check(f"{tag}: lnL fast - reference", tot["fast"][0] - tot["numpy"][0], 1e-6)
        check(f"{tag}: largest per-star difference",
              max(np.max(np.abs(tot["fast"][1][k] - tot["numpy"][1][k])) for k in tot["fast"][1]), 1e-6)
        f, g = LK.loglike_grad(T, D, 1.0, v0, d, e)
        check(f"{tag}: lnL from loglike_grad", f - tot["fast"][0], 1e-7)
        P = dict(r0=1.0, v0=v0, d=d, **e)
        for k in [k for k in P if k != "R_gaia"]:
            hs, L = 1e-6, []
            for sgn in (1, -1):
                q = dict(P)
                q[k] = q[k] * np.exp(sgn * hs) if k in LK.LOG_KEYS else q[k] + sgn * hs
                L.append(LK.loglike(T, D, q["r0"], q["v0"], q["d"], {x: q[x] for x in e}))
            fd = (L[0] - L[1]) / (2 * hs)
            check(f"{tag}: dlnL/d{k} analytic vs finite difference (relative)",
                  (g[k] - fd) / max(1.0, abs(fd)), 1e-2 if k == "r0" else 1e-3)
print(f"\n{n_ok} passed, {n_bad} failed")
sys.exit(n_bad > 0)
