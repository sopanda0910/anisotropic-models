"""Step 1 of the AGAMA trial (Windows venv): export one of our King models and reference numbers.

Units: r0 = 1, v0 = 1 (so W0 is the potential depth). Writes data/interim/agama_trial.npz with the model
profiles, projected moments, LOS velocity tables, and p(PM | R) of 400 mock stars with errors.
Usage: PYTHONPATH=. .venv/Scripts/python scripts/agama_trial/export_model.py
"""
import os, sys, time
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from gcdf.df import f1_lowered_isothermal, h_isotropic
from gcdf.selfconsistent import solve_mode2
from gcdf.vdf import vdf_table, TABLE_NR, TABLE_NV
from gcdf import likelihood as LK

W0, g = 5.0, 2.0
t = time.time(); m = solve_mode2(f1_lowered_isothermal(g), h_isotropic(), W0); t_solve = time.time() - t
t = time.time(); T = vdf_table(m, nR=TABLE_NR, n=TABLE_NV, keep3=False); t_table = time.time() - t
Rv = np.array([0.1, 1.0, 3.0, 10.0, 20.0])
V = vdf_table(m, R=Rv, n=100, nz=96, keep3=False)
r = np.geomspace(0.02, 0.98 * m.r_t, 60)
mom = m.moments(r)
rng = np.random.default_rng(1)
N = 400
R = np.exp(rng.uniform(np.log(0.1), np.log(20), N))
sig = np.interp(R, T.R, np.sqrt(T.mom["sR2"]))
err = rng.uniform(0.05, 0.4, N)
u = rng.normal(size=(N, 2)) * np.hypot(sig, err)[:, None]
s = dict(u=u, C=np.stack([err**2, 0 * err, err**2], 1))
p = LK._pm_fast(T, R, s, 1.0, 0.0, 1.0, False)[:, 0]
t = time.time()
for _ in range(20):
    LK._pm_fast(T, R, s, 1.0, 0.0, 1.0, False)
t_p = (time.time() - t) / 20
np.savez(os.path.join(ROOT, "data", "interim", "agama_trial.npz"), W0=W0, g=g, r_t=m.r_t, r=r, rho=mom["rho"],
         sr2=mom["rho_sr2"] / mom["rho"], phi=m.pot.phi(r), rgrid=m.r, rhogrid=m.rho, TR=T.R, TSigma=T.Sigma, TsR2=T.mom["sR2"],
         Rv=Rv, los=V.los, V=V.V, R=R, u=u, err=err, p=p, times=[t_solve, t_table, t_p])
print(f"King W0={W0} g={g}: r_t {m.r_t:.4f}; solve {t_solve:.2f} s, tables {t_table:.2f} s, 400 stars {1e3*t_p:.2f} ms")
