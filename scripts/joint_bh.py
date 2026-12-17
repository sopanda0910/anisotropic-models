"""Black-hole profile with everything the data cannot pin down set free (THEORY §23).

For each black-hole mass mu (fraction of the stellar mass) the joint ln L is maximised over
    density     W0, g, ln r0 of the escaper model (its tail, q and eta, held at this cluster's counts-only fit: it acts
                far out) and the core correction c0..c3 (gcdf/flexcore.py);
    anisotropy  outer alpha (r_a fixed at 3 r_h: r_a and alpha are degenerate along a ridge, UPDATE.md §8.2) and the
                central zone beta_in, ln r_in;
    cusp        slope gamma and ln k (join radius k G M_bh / sigma0^2), only when mu > 0;
    scales      ln v0 and ln d (with the catalogue distance prior).

    J = velocity ln L (which already holds the Gaia positions)  +  HST count ln L  -  sum c^2 / (2 * 1^2)  -  penalty.

* Both the Gaia positions and the HST counts use the surface density of the model's actual f (its tables). Where the
  inversion asks for f < 0 the tables use f = 0; the model is then still a valid f >= 0, but its density differs from
  the density its gravity was computed from. The penalty, 1000 x (excess over 2%), acts on that difference at
  0.01-5 r0, i.e. on self-consistency where it matters, not on the raw sign of f (2026-12-17 pre-flight: a tiny black
  hole makes f dip below zero at the bottom of the stellar potential, which changed nothing observable but gave a
  jump of 130 in J with a penalty on min f).
* The weak prior on c keeps the correction from wandering where no star constrains it; it allows factors of e.
* v0 and d are ordinary parameters (not refitted inside each evaluation): J is then deterministic and smooth, and a
  change of v0 or d needs no new model.

Maximisation: Newton steps in scaled parameters (scales from the curvatures measured in the pre-flight, so one unit
changes J by about 1), with bounds and an adaptive trust region (starts at 3 units; doubled after good steps, cut
after rejected ones; after two rejections in a row the diagonal of the curvature is used instead). The curvature matrix is measured once per cluster
by finite differences (~120 evaluations) and kept current by BFGS updates; the gradient is a forward difference of
0.3 units with its curvature bias removed. (L-BFGS-B needed 780 evaluations, 35 min, for one maximisation in the pre-flight: it takes a full gradient
at every trial point.) Two starts at every mass: the best solution of the previous mass and a deliberately different
one; the better is kept and both are recorded (start dependence). The 95% limit is where the profile falls 1.353
below its maximum.

Usage: PYTHONPATH=. .venv/Scripts/python -u scripts/joint_bh.py real | check --bh 0.01 --seed 20003
Output: data/interim/NGC6121_joint_bh_<tag>.json
"""

import os, sys, json, time, argparse
from collections import OrderedDict
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fixed_rho as X  # noqa: E402
import fixed_rho_mocks as M  # noqa: E402
from darkcore_run import limit  # noqa: E402
from gcdf import likelihood as LK  # noqa: E402
from gcdf.clcore import CLForm, BoundBase  # noqa: E402
from gcdf.flexcore import ShapedBase, surface_excess  # noqa: E402
from gcdf.fastfix import FastEscaper, fit_one  # noqa: E402
from gcdf.freeform import Fit  # noqa: E402

# free parameters: name, lower bound, upper bound, scale (one unit of the optimiser's coordinates; from the
# curvatures measured in the pre-flight, so that one unit changes J by roughly 1)
PAR = [
    ("W0", 1.5, 12.0, 0.02),
    ("g", 0.5, 3.2, 0.03),
    ("lnr0", -1.5, 3.0, 0.01),
    ("c0", -2.5, 2.5, 0.06),
    ("c1", -2.5, 2.5, 0.15),
    ("c2", -2.5, 2.5, 0.1),
    ("c3", -2.5, 2.5, 0.04),
    ("alpha", -8.0, 1.0, 0.2),
    ("beta_in", -0.5, 0.5, 0.03),
    ("lnr_in", np.log(0.05), np.log(10.0), 0.2),
    ("gamma", 0.55, 1.75, 0.1),
    ("lnk", np.log(0.5), np.log(8.0), 0.08),
    ("lnv0", -1.0, 4.0, 0.005),
    ("lnd", -1.0, 2.0, 0.01),
]
NAMES = [p[0] for p in PAR]
LO, HI, SC = (np.array([p[i] for p in PAR]) for i in (1, 2, 3))
NM = 12  # the first NM parameters define the model; the last two are the scales
CUSP = [NAMES.index("gamma"), NAMES.index("lnk")]
SIG_C = 1.0  # prior width of each core coefficient (in ln of the density)
TOL_RHO, R_CHK = 0.02, np.geomspace(0.01, 5.0, 24)  # self-consistency tolerance and where it is checked [r0]
STEP = 0.3  # gradient step, scaled units: J has noise ~0.03, so a step of 0.1 gave gradient noise ~0.3 (pre-flight P5)
# The first mass stands for "no black hole". It is 1e-5, not 0: with any black hole the inversion asks for f < 0 at the
# bottom of the stellar potential, and the clipped f shifts the innermost density by ~1%; J is continuous for mu > 0
# but 0.18 lower than at exactly mu = 0 (pre-flight P3). Using 1e-5 keeps the whole profile in one continuous family.
MU = (1e-5, 0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.02, 0.025, 0.03)
OUT = X.OUT.replace("fixed_rho.json", "joint_bh_{}.json")


class Joint:
    """The joint likelihood of one cluster (real or fake): data d, HST count radii Rh."""

    def __init__(self, S, d, Rh, verbose=True):
        self.S, self.d, self.Rh, self.verbose = S, d, Rh, verbose
        self.sd = LK.d_prior_sd(S.P)
        self.C = M.counts(S, d, Rh)
        # counts-only density: the starting point, and the tail parameters that stay fixed
        t = time.time()
        self.q0, self.lc0, _, _ = M.fit_density(self.C, S.q)
        self.t_dens = time.time() - t
        self.models = OrderedDict()  # recently built models, by their parameters
        self.n = self.nm = 0

    def theta0(self):
        """Default start: the counts-only density, no correction, M4's anisotropy, no central zone, BW cusp, and the
        best v0 and d of that model (fitted once)."""
        th = np.array([self.q0[0], self.q0[1], self.q0[2], 0, 0, 0, 0, M.AL, 0.0, 0.0, 1.75, 0.0, 0.0, 0.0])
        m = self.model(th, 0.0)
        _, _, _, y, _ = X.profile(m["ff"], self.d, dict(self.S.best, r0=m["r0"]), self.S.P)
        th[12:] = y
        return th

    def model(self, th, mu):
        """Model for the first NM parameters at mass mu, with its HST ln L and self-consistency (cached)."""
        key = (mu,) + tuple(np.round(th[:NM], 9))
        if key in self.models:
            self.models.move_to_end(key)
            return self.models[key]
        self.nm += 1
        q = np.r_[th[:3], self.q0[3:]]
        e = FastEscaper(q[0], q[1], np.exp(q[3]), np.exp(q[4]))
        base = ShapedBase(BoundBase(e), th[3:7])
        r0 = float(np.exp(q[2]))
        ff = CLForm(base, ((mu, 0.0),) if mu > 0 else (), M.RA * M.RH / r0, th[7],
                    r_in=float(np.exp(th[9])), beta_in=th[8], cusp_gamma=th[10], cusp_k=float(np.exp(th[11])))
        # surface density of the model's actual f (tables), against the density its gravity comes from
        lS = np.log(np.maximum(ff.S0, 1e-300))
        sig = lambda R: np.exp(np.interp(np.log(np.maximum(R, ff.R[0])), np.log(ff.R), lS))
        tgt = X.surface(e, R_CHK) + surface_excess(base, R_CHK, ff.model)
        mis = float(np.max(np.abs(sig(R_CHK) / tgt - 1)))
        # HST counts: radii given their number, p(R) ~ R Sigma(R) inside R_HST (as fixed_rho.Counts.lnl)
        y = np.geomspace(1e-3, X.R_HST, 800)
        s = lambda R: sig(np.asarray(R) / r0)
        hst = float(np.log(s(self.Rh)).sum() - len(self.Rh) * np.log(np.trapezoid(y * y * s(y), np.log(y))))
        m = dict(ff=ff, base=base, r0=r0, hst=hst, mis=mis, pen=1e3 * max(0.0, mis - TOL_RHO))
        self.models[key] = m
        if len(self.models) > 16:
            self.models.popitem(last=False)
        return m

    def J(self, th, mu, full=False):
        """Joint ln L (see module docstring); full=True also returns a dictionary of its parts."""
        self.n += 1
        try:
            m = self.model(th, mu)
        except (ValueError, IndexError, FloatingPointError, np.linalg.LinAlgError, ZeroDivisionError):
            return (-1e7, {}) if full else -1e7
        v0, dd = float(np.exp(th[12])), float(np.exp(th[13]))
        F = Fit(m["ff"], self.d, dict(self.S.best, r0=m["r0"], v0=v0, d=dd))
        vel = fit_one(F)["obj"] - 0.5 * ((dd - self.S.P["D"]) / self.sd) ** 2
        prior = -0.5 * float(np.sum(th[3:7] ** 2)) / SIG_C**2
        tot = vel + m["hst"] + prior - m["pen"]
        if full:
            ff = m["ff"]
            return tot, dict(vel=vel, hst=m["hst"], prior=prior, pen=m["pen"], mismatch=m["mis"], g_neg=ff.g_neg,
                             residual=ff.residual, v0=v0, d=dd, M_cusp=ff.model.M_cusp,
                             dM_core=m["base"].dM / m["base"].M_star)
        return tot

    def _signs(self, th, h):
        """+1 or -1 per parameter: step inwards where a forward step would cross the upper bound."""
        return np.where(th + SC * h > HI, -1.0, 1.0)

    def hessian(self, th, mu, h=0.5):
        """Curvature matrix of J in scaled units at th (all parameters), by forward differences of step h.
        The two scale parameters are visited first for each i, while the model of the step in i is still cached."""
        n = len(PAR)
        sg = self._signs(th, h)
        x = lambda d: np.clip(th + SC * d, LO, HI)
        E = np.eye(n) * h * sg[:, None]
        f0 = self.J(th, mu)
        fi = np.array([self.J(x(E[i]), mu) for i in range(n)])
        H = np.zeros((n, n))
        for i in range(n):
            for j in [k for k in range(NM, n) if k >= i] + [k for k in range(i, NM)]:
                fij = self.J(x(E[i] + E[j]), mu)
                H[i, j] = H[j, i] = (fij - fi[i] - fi[j] + f0) / (sg[i] * sg[j] * h * h)
        return H

    def grad(self, th, mu, idx, f0, B=None):
        """Forward-difference gradient of J in scaled units over the parameters idx (scale parameters last, so the
        base model is still cached). With B (minus the curvature), the bias of the forward difference,
        -B_ii s h / 2, is removed."""
        sg = self._signs(th, STEP)
        g = np.zeros(len(idx))
        for k, i in enumerate(idx):
            x = th.copy()
            x[i] = np.clip(th[i] + sg[i] * STEP * SC[i], LO[i], HI[i])
            g[k] = (self.J(x, mu) - f0) / (sg[i] * STEP)
            if B is not None:
                g[k] += 0.5 * B[k, k] * sg[i] * STEP
        return g

    def maximise(self, th0, mu, H, maxit=25, trust=3.0):
        """Maximise J at mass mu from th0 by Newton steps with the curvature matrix H (scaled units), kept current by
        BFGS updates. H is updated in place. Returns (J, theta, evaluations, iterations, predicted remaining gain)."""
        free = np.ones(len(PAR), bool)
        if mu < 1e-4:
            free[CUSP] = False  # the cusp of a negligible black hole has no effect
        idx = np.where(free)[0]
        n0 = self.n
        th = np.clip(th0, LO, HI)
        f = self.J(th, mu)
        # B approximates minus the curvature (positive definite), in the free parameters
        B = -H[np.ix_(idx, idx)]
        w, V = np.linalg.eigh(0.5 * (B + B.T))
        B = V @ np.diag(np.maximum(w, 0.3)) @ V.T
        g = self.grad(th, mu, idx, f, B)
        pred, it, fails = np.inf, 0, 0
        for it in range(1, maxit + 1):
            step = np.linalg.solve(B, g)
            nr = np.linalg.norm(step)
            if nr > trust:
                step *= trust / nr
            # bounds: shorten the step to stay inside (in scaled units)
            lo, hi = (LO[idx] - th[idx]) / SC[idx], (HI[idx] - th[idx]) / SC[idx]
            step = np.clip(step, lo, hi)
            pred = float(g @ step - 0.5 * step @ B @ step)
            if pred < 0.05:
                break
            x = th.copy()
            x[idx] = np.clip(th[idx] + SC[idx] * step, LO[idx], HI[idx])
            fx = self.J(x, mu)
            ratio = (fx - f) / pred
            if fx <= f:
                # rejected: shrink the trust region; after two failures in a row fall back to the diagonal of B
                # (closer to steepest ascent), which is safer far from where B was measured
                fails += 1
                trust = 0.4 * min(trust, np.linalg.norm(step))
                if fails == 2:
                    B = np.diag(np.maximum(np.diag(B), 0.3))
                if trust < 0.05 or fails > 4:
                    break
                continue
            fails = 0
            g_new = self.grad(x, mu, idx, fx, B)
            # BFGS update of B with s = step, y = -(change of gradient)
            sv, yv = (x[idx] - th[idx]) / SC[idx], g - g_new
            if sv @ yv > 1e-8:
                Bs = B @ sv
                B = B + np.outer(yv, yv) / (yv @ sv) - np.outer(Bs, Bs) / (sv @ Bs)
            if ratio > 0.75 and np.linalg.norm(step) > 0.9 * trust:
                trust = min(2 * trust, 12.0)
            elif ratio < 0.25:
                trust *= 0.5
            th, f, g = x, fx, g_new
        H[np.ix_(idx, idx)] = -B
        return f, th, self.n - n0, it, pred

    def alternative(self, th, mu):
        """A deliberately different start: other core correction, opposite central anisotropy, other cusp."""
        a = th.copy()
        a[3:7] = th[3:7] + np.array([0.3, -0.2, 0.1, 0.0])
        a[8] = -0.15 if th[8] >= 0 else 0.15
        a[9] = np.log(1.5)
        if mu > 0:
            a[10] = 1.0 if th[10] > 1.375 else 1.75
            a[11] = np.log(2.5) if th[11] < np.log(1.5) else 0.0
        return a

    def profile(self, mus=MU, stop=4.0, log=None):
        """Profile of J over mu, two starts per mass. Returns a list of dictionaries, one per mass."""
        out, th = [], self.theta0()
        t = time.time()
        # one curvature matrix, measured with a black hole of 0.5% so that the cusp parameters act; reused (and updated)
        # at every mass
        self.H = self.hessian(th, 0.005)
        self.t_hess = time.time() - t
        if self.verbose:
            print(f"  curvature matrix: {time.time() - t:.0f} s; diagonal {np.round(np.diag(self.H), 2)}", flush=True)
        for mu in mus:
            t = time.time()
            res = []
            for nm, st in (("warm", th), ("alt", self.alternative(th, mu))):
                H = self.H.copy()
                v, x, ne, it, pr = self.maximise(st, mu, H)
                res.append((v, x, nm, ne, it, pr, H))
            res.sort(key=lambda z: -z[0])
            self.H = res[0][6]
            v, x = res[0][0], res[0][1]
            _, parts = self.J(x, mu, full=True)
            row = dict(mu=mu, J=v, theta=dict(zip(NAMES, map(float, x))), parts=parts,
                       starts={z[2]: dict(J=z[0], evals=z[3], iters=z[4], pred=z[5], theta=list(map(float, z[1])))
                               for z in res},
                       seconds=time.time() - t)
            out.append(row)
            th = x
            if self.verbose:
                p = row["theta"]
                print(f"  mu {100 * mu:5.2f}%: J {v:.2f} (starts {', '.join(f'{z[2]} {z[0] - v:+.2f} [{z[4]} it]' for z in res)}) | "
                      f"c {np.round(x[3:7], 2)} beta_in {p['beta_in']:+.3f} r_in {np.exp(p['lnr_in']):.2f} alpha {p['alpha']:+.2f}"
                      f" gamma {p['gamma']:.2f} k {np.exp(p['lnk']):.2f} | W0 {p['W0']:.2f} g {p['g']:.2f} r0 {np.exp(p['lnr0']):.3f}"
                      f" | v0 {parts.get('v0', 0):.3f} d {parts.get('d', 0):.3f} mismatch {parts.get('mismatch', 0):.3f} | "
                      f"{sum(z[3] for z in res)} evals {row['seconds']:.0f} s", flush=True)
            if log is not None:
                log(out)
            if v < max(z["J"] for z in out) - stop:
                break
        return out


def summary(rows):
    """Profile relative to its maximum and the one-sided 95% upper limit on mu."""
    prof = [[r["mu"], r["J"]] for r in rows]
    top = max(p[1] for p in prof)
    return dict(profile=[[m, v - prof[0][1]] for m, v in prof], gain=top - prof[0][1],
                mu_best=max(prof, key=lambda p: p[1])[0], limit=limit(prof))


def run(tag, S, d, Rh, extra=None):
    """Full joint profile of one cluster; writes OUT.format(tag) after every mass."""
    t = time.time()
    jt = Joint(S, d, Rh)
    print(f"  counts-only density {np.round(jt.q0, 3)} ({jt.t_dens:.0f} s)", flush=True)

    def log(rows):
        res = dict(tag=tag, q0=jt.q0.tolist(), rows=rows, **summary(rows), seconds=time.time() - t, **(extra or {}))
        json.dump(res, open(OUT.format(tag), "w"), indent=1)
        return res

    rows = jt.profile(log=log)
    res = log(rows)
    print(f"  profile {np.round([v for _, v in res['profile']], 2)}; gain {res['gain']:.2f} at {100 * res['mu_best']:.2f}%;"
          f" 95% limit {100 * res['limit']:.2f}% | {time.time() - t:.0f} s, {jt.n} evaluations", flush=True)
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("real", "check"))
    ap.add_argument("--bh", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=20001)
    a = ap.parse_args()
    S = M.Setup()
    if a.stage == "real":
        print("M4", flush=True)
        run("real", S, S.data, S.Rh)
    else:
        mk, Rh, sh = S.draw(a.bh, a.seed)
        print(f"fake cluster: BH {100 * a.bh}%, seed {a.seed}", flush=True)
        run(f"check_{a.bh}_{a.seed}", S, mk, Rh, extra=dict(bh=a.bh, seed=a.seed, s_true=sh))
