"""Does an f >= 0 exist for the Jeans solutions of M4? (THEORY §24, step 2 of the 2026-12-17 plan)

The Jeans equation fixes only second moments; a Jeans solution is physical only if some distribution function f >= 0
has the same density, potential and anisotropy. For a chosen Jeans solution theta (black-hole profile of M4) this
script builds the exact distribution-function model (gcdf.clcore.CLForm) with
    density      the same escaper reference times the same correction (gcdf.flexcore.ShapedBase with the Jeans
                 coefficients c and range 0.02-40 arcmin)
    black hole   the same mass fraction, with the same cusp slope and join radius
    anisotropy   the two-radius Cuddeford-Louis family, its parameters (r_a, alpha) fitted to the Jeans beta(r)
and reports: min f / max f (>= 0 required), the inversion residual, the largest difference between the two beta(r),
and the shapes of the projected dispersions (ratio DF / Jeans, which must be flat: the velocity scale is free).

Usage: PYTHONPATH=. .venv/Scripts/python -u scripts/jeans_df_check.py [tag=real]
Output: data/interim/jeans_df_check_<tag>.json
"""

import os, sys, json, time
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jeans_fit as F  # noqa: E402
from gcdf.clcore import CLForm, BoundBase  # noqa: E402
from gcdf.escapers import Escaper  # noqa: E402
from gcdf.flexcore import ShapedBase  # noqa: E402

ROOT = F.ROOT
tag = sys.argv[1] if len(sys.argv) > 1 else "real"
q = json.load(open(os.path.join(ROOT, "data/interim/NGC6121_fixed_rho.json")))["q"]
r0 = float(np.exp(q[2]))  # arcmin
b0 = BoundBase(Escaper(q[0], q[1], np.exp(q[3]), np.exp(q[4])))
Fi = F.Fit(tag)
prof = json.load(open(F.OUT.format(tag, "mu")))
rows = prof["rows"]
best = max(rows, key=lambda r: r["lnL"])
# solutions checked: no black hole, the best mass, and the largest mass inside the 95% limit
lim = prof["limit"]
cases = [("mu = 0", rows[0]), ("best", best)]
inside = [r for r in rows if r["x"] <= lim]
if inside and inside[-1] is not best:
    cases.append(("largest mass inside the 95% limit", inside[-1]))
R_CMP = np.geomspace(0.05, 12.0, 25)  # arcmin: inside ~13 r0, where bound stars dominate (escapers are isotropic and pull beta to 0 further out)
r_cmp = R_CMP / r0
out = []
for label, row in cases:
    t0 = time.time()
    th = np.array(row["theta"])
    P = {n: th[i] for i, n in enumerate(F.NAMES)}
    mJ = Fi.model(th)
    base = ShapedBase(b0, th[F.IC], r_lo=0.02 / r0, r_hi=40.0 / r0)
    mu = P["mu"]
    # the Jeans join radius x_j = k mu / s0 [arcmin]; the DF model's is k_D mu M*/sigma0^2 [r0]
    k_D = float(np.exp(P["lnk"]) / Fi.J.s0 * base.sig2 / (r0 * base.M_star)) if mu > 0 else 1.0
    parts = ((mu, 0.0),) if mu > 0 else ()
    betaJ = np.interp(np.log(R_CMP), Fi.J.lx, mJ["beta"])

    def build(z, fast=True):
        kw = dict(n=8, nR=6, nz=8) if fast else {}
        return CLForm(base, parts, ra=float(np.exp(z[0])), alpha=float(z[1]), cusp_gamma=P["gc"], cusp_k=k_D, **kw)

    def cost(z):
        try:
            b = build(z).moments(r_cmp)["beta"]
        except Exception:
            return 1e3
        return float(np.sum((b - betaJ) ** 2))

    z0 = np.array([np.log(np.exp(P["lnxa"]) / r0), P["beta_inf"]])
    res = minimize(cost, z0, method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-6, maxfev=80))
    ff = build(res.x, fast=False)
    mo = ff.moments(r_cmp)
    # projected dispersions of the DF tables (cell centres) against the Jeans curves; shapes only
    h = ff.n // 2
    dv = 2 * ff.V / ff.n
    v = (np.arange(h) + 0.5)[None, :] * dv[:, None]
    pm, los = ff.pm[..., 0], ff.los[..., 0]
    tab = dict(s_R=(pm * v[:, :, None] ** 2).sum((1, 2)) / pm.sum((1, 2)),
               s_T=(pm * v[:, None, :] ** 2).sum((1, 2)) / pm.sum((1, 2)),
               s_los=(los * v**2).sum(1) / los.sum(1))
    shape = {}
    for k in ("s_R", "s_T", "s_los"):
        dfv = np.exp(np.interp(np.log(R_CMP / r0), np.log(ff.R), np.log(tab[k])))
        jv = np.exp(np.interp(np.log(R_CMP), Fi.J.lR, np.log(mJ[k])))
        rat = dfv / jv
        shape[k] = float(np.max(np.abs(rat / np.median(rat) - 1)))
    rec = dict(case=label, mu=mu, lnL=row["lnL"], g_neg=float(ff.g_neg), residual=float(ff.residual),
               ra_arcmin=float(np.exp(res.x[0]) * r0), alpha=float(res.x[1]),
               beta_max_diff=float(np.max(np.abs(mo["beta"] - betaJ))), dispersion_shape_max_diff=shape,
               jeans=dict(beta0=P["beta0"], beta_inf=P["beta_inf"], xa=float(np.exp(P["lnxa"])), gc=P["gc"]))
    out.append(rec)
    print(f"{label:35s} mu {mu:.4f}: min/max f {ff.g_neg:+.2e} (>= 0 needed), residual {ff.residual:.1e}; "
          f"CL r_a {rec['ra_arcmin']:.1f}' alpha {rec['alpha']:+.2f} vs Jeans x_a {rec['jeans']['xa']:.1f}' "
          f"beta_inf {P['beta_inf']:+.2f}; |beta_DF - beta_J| <= {rec['beta_max_diff']:.3f}; dispersion shapes "
          f"{ {k: round(v, 3) for k, v in shape.items()} }  ({time.time() - t0:.0f} s)", flush=True)
json.dump(out, open(os.path.join(ROOT, f"data/interim/jeans_df_check_{tag}.json"), "w"), indent=1)
