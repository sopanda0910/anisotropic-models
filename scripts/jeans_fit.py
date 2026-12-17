"""Black-hole and dark-mass limits from the fast Jeans model (gcdf/jeans.py, THEORY §24).

Star-by-star likelihood, with the same data terms as the distribution-function fits (scripts/joint_bh.py) but the
velocity distribution at each projected radius taken to be Gaussian with the Jeans moments:

  Gaia     positions and proper motions together: extended (Poisson) likelihood of N Sigma(R) p_cl(u|R) + n_f b(u)
           with the completeness-weighted area integral; N and n_f are profiled (maximised) at each model
  HST      proper motions given position: per radial cell a cluster fraction e (profiled, prior logit e ~ N(4, 3^2))
           mixing p_cl(u|R) with the field density b
  LOS      line-of-sight velocities given position, the same way, with the broad outlier term of the M4 fit
  counts   radii of the HST count stars inside R_HST: p(R) ~ R Sigma(R)
  p_cl     2D Gaussian in (mu_R, mu_T) with variances sigma_R^2/k^2, sigma_T^2/k^2 plus the star's error covariance;
           1D Gaussian sigma_los^2 + error variance for LOS (k = 4.7405 D km/s per mas/yr)

Parameters (bounds in PAR): ln M* [Msun], ln D [kpc] with the catalogue prior, the anisotropy (beta_0, beta_inf,
ln x_a [arcmin], ln n), the density correction c_1..c_K (prior N(0, 1) each), and the dark masses: black hole mu and
extended Plummer component mu_d with scale ln a_d [arcmin], both as fractions of M*.

Physical condition: a model is admitted only if beta(r) <= gamma(r)/2 at every radius, gamma = -dln nu/dln r. This is
necessary for f >= 0 at the centre (An & Evans 2006) and, for the families studied so far, everywhere (Ciotti &
Morganti 2010). It is applied as a steep penalty so that the optimiser can feel it.

Results:
  profile   for each black-hole (or dark-mass) fraction on a grid, maximise over everything else from several starts;
            95% one-sided limit where the profile drops 1.353 below its maximum
  mcmc      posterior with flat priors on mu and mu_d (emcee); 95% credible upper limits

Usage: PYTHONPATH=. .venv/Scripts/python -u scripts/jeans_fit.py profile real | profile fake_0.01_20003 | mcmc real
"""

import os, sys, json, time, argparse
import numpy as np
from scipy.optimize import minimize

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from gcdf.jeanslike import JeansLike  # noqa: E402

DATA = os.path.join(ROOT, "data/interim/jeans_{}.npz")
OUT = os.path.join(ROOT, "data/interim/jeans_{}_{}.json")
K = 8  # number of density correction functions
# name, lower bound, upper bound, start
PAR = ([("lnM", np.log(1e4), np.log(1e6), np.log(9e4)), ("lnD", np.log(1.0), np.log(3.0), np.log(1.85)),
        ("beta0", -3.0, 0.9, 0.0), ("beta_inf", -5.0, 0.9, -0.5), ("lnxa", np.log(0.05), np.log(100.0), np.log(10.0)),
        ("lnn", np.log(0.5), np.log(6.0), np.log(2.0))]
       + [(f"c{k}", -4.0, 4.0, 0.0) for k in range(K)]
       + [("mu", 0.0, 0.1, 0.0), ("mu_d", 0.0, 2.0, 0.0), ("lnad", np.log(0.005), np.log(300.0), np.log(0.3)),
          ("gc", 0.75, 1.75, 1.75), ("lnk", np.log(0.5), np.log(8.0), 0.0)])
NAMES = [p[0] for p in PAR]
LO, HI, X0 = (np.array([p[i] for p in PAR]) for i in (1, 2, 3))
IX = {n: i for i, n in enumerate(NAMES)}
IC = slice(IX["c0"], IX["c0"] + K)
GDSAI_R = (1e-3, 30.0)  # radii [arcmin] where beta <= gamma/2 is required
PEN = 1e4  # penalty per (excess of beta over gamma/2)^2


class Fit:
    """Parameters -> Jeans model -> likelihood (gcdf.jeanslike.JeansLike) plus priors and the physical condition."""

    def __init__(self, tag):
        self.tag = tag
        self.L = JeansLike(DATA.format(tag), K=K)
        self.J, self.truth = self.L.J, self.L.truth
        self.D0, self.eD = self.L.D0, self.L.eD
        self._gsel = (self.J.x > GDSAI_R[0]) & (self.J.x < GDSAI_R[1])
        self.n_eval = 0

    def model(self, th):
        """Jeans moments for parameter vector th (dimensionless, per G M*/c)."""
        return self.J.solve(th[IC], th[IX["beta0"]], th[IX["beta_inf"]], th[IX["lnxa"]], n=np.exp(th[IX["lnn"]]),
                            mu=th[IX["mu"]], mu_d=th[IX["mu_d"]], a_d=np.exp(th[IX["lnad"]]),
                            gc=th[IX["gc"]], k=np.exp(th[IX["lnk"]]))

    def gdsai(self, m, mu=0.0):
        """Largest violation of the conditions for f >= 0 (<= 0 for admitted models):
        beta <= gamma/2 inside GDSAI_R (gamma = -dln nu/dln r; An & Evans 2006, Ciotti & Morganti 2010), and, where the
        black hole holds more mass than the stars inside r, gamma >= beta + 1/2 (THEORY §23: an f >= 0 in a Kepler
        potential needs gamma > beta + 1/2)."""
        gam = -np.gradient(np.log(np.maximum(m["nu"], 1e-300)), self.J.lx)
        ex = float(np.max((m["beta"] - 0.5 * gam)[self._gsel]))
        if mu > 0:
            kep = (mu > m["m"] - mu) & (self.J.x > 1e-3)
            if kep.any():
                ex = max(ex, float(np.max((m["beta"] + 0.5 - gam)[kep])))
        return ex

    def _model_part(self, th):
        """(data-facing curves V, ln prior - penalty, gdsai excess) of th: everything except the stars."""
        m = self.model(th)
        V = self.L.curves(m, th[IX["lnM"]], th[IX["lnD"]])
        D = np.exp(th[IX["lnD"]])
        ex = self.gdsai(m, th[IX["mu"]])
        pri = -0.5 * ((D - self.D0) / self.eD) ** 2 - 0.5 * np.sum(th[IC] ** 2) - PEN * max(ex, 0.0) ** 2
        return V, pri, ex

    def lnl(self, th, full=False):
        """ln L + ln prior - penalty at th."""
        self.n_eval += 1
        if np.any(th < LO) or np.any(th > HI):
            return -np.inf
        V, pri, ex = self._model_part(th)
        if not np.all(np.isfinite(V)):
            return -np.inf
        f, _, parts = self.L.data(V, grad=False)
        if full:
            return dict(parts, prior_pen=pri, gdsai=ex, total=f + pri)
        return f + pri

    def lnl_grad(self, th, free, h=1e-5):
        """(ln L + ln prior - penalty, its gradient over the parameters free): exact in the data curves, central
        differences of step h for the Jeans model (see gcdf/jeanslike.py)."""
        self.n_eval += 1
        V, pri, _ = self._model_part(th)
        if not np.all(np.isfinite(V)):
            return -np.inf, np.zeros(len(free))
        f, gV, _ = self.L.data(V)
        g = np.zeros(len(free))
        for k, i in enumerate(free):
            hi = h * max(1.0, abs(th[i]))
            tp, tm = th.copy(), th.copy()
            tp[i] = min(th[i] + hi, HI[i])
            tm[i] = max(th[i] - hi, LO[i])
            Vp, pp, _ = self._model_part(tp)
            Vm, pm, _ = self._model_part(tm)
            dt = tp[i] - tm[i]
            g[k] = np.sum(gV * (Vp - Vm)) / dt + (pp - pm) / dt
        return f + pri, g


# ----- maximisation and profile -----------------------------------------------------------------------------------
def maximise(Fi, th0, fixed=(), maxiter=500):
    """Maximise Fi.lnl over the parameters not in fixed (dict index -> value) from th0 by L-BFGS-B with the
    gradient of Fit.lnl_grad. Returns (lnL, theta)."""
    fixed = dict(fixed)
    free = np.array([i for i in range(len(PAR)) if i not in fixed])
    base = np.clip(np.array(th0, float), LO, HI)
    for i, v in fixed.items():
        base[i] = v
    sc = np.minimum(HI - LO, 2.0)[free] * 0.1  # working units: a tenth of the range, at most 0.2

    def full(z):
        th = base.copy()
        th[free] = base[free] + z * sc
        return th

    def fg(z):
        f, g = Fi.lnl_grad(full(z), free)
        if not np.isfinite(f):
            return 1e10, np.zeros_like(z)
        return -f, -g * sc

    bnds = [((LO[i] - base[i]) / sc[k], (HI[i] - base[i]) / sc[k]) for k, i in enumerate(free)]
    r = minimize(fg, np.zeros(len(free)), jac=True, method="L-BFGS-B", bounds=bnds,
                 options=dict(maxiter=maxiter, ftol=1e-13, gtol=1e-5, maxcor=30))
    th = full(r.x)
    return Fi.lnl(th), th


def starts(rng, n):
    """n starting points: the default and random draws across the anisotropy and density-correction ranges."""
    out = [X0.copy()]
    for _ in range(n - 1):
        th = X0.copy()
        th[IX["beta0"]] = rng.uniform(-1.0, 0.0)
        th[IX["beta_inf"]] = rng.uniform(-2.0, 0.5)
        th[IX["lnxa"]] = rng.uniform(np.log(1.0), np.log(30.0))
        th[IC] = rng.normal(0, 0.3, K)
        out.append(th)
    return out


def profile(Lk, which, grid, n_start=4, seed=1, other_free=False, log=print, extra_fixed=None):
    """Profile of the maximised ln L over the fraction `which` ('mu' or 'mu_d') on grid. The other dark component is
    held at zero (separate scenarios, as Vitral et al. 2022) unless other_free. At every point: the best of the
    previous point's solution and n_start fresh starts (start dependence is recorded)."""
    rng = np.random.default_rng(seed)
    i = IX[which]
    fix = {} if other_free else {IX["mu_d" if which == "mu" else "mu"]: 0.0}
    fix.update(extra_fixed or {})
    rows, prev = [], None
    for v in grid:
        t = time.time()
        cands = starts(rng, n_start) + ([prev] if prev is not None else [])
        res = [maximise(Lk, th, {i: v, **fix}) for th in cands]
        vals = np.array([r[0] for r in res])
        b = int(np.argmax(vals))
        prev = res[b][1]
        parts = Lk.lnl(prev, full=True)
        rows.append(dict(x=float(v), lnL=float(vals[b]), spread=float(np.sort(vals)[-1] - np.sort(vals)[-2])
                         if len(vals) > 1 else 0.0, all=vals.tolist(), theta=prev.tolist(),
                         parts={k: float(w) for k, w in parts.items()}))
        log(f"  {which} = {v:.4f}: lnL {vals[b]:.2f}  starts {np.round(vals - vals[b], 2)}  "
            f"beta0 {prev[IX['beta0']]:+.2f} beta_inf {prev[IX['beta_inf']]:+.2f} xa {np.exp(prev[IX['lnxa']]):.1f}' "
            f"D {np.exp(prev[IX['lnD']]):.3f} M {np.exp(prev[IX['lnM']]):.3g}  gdsai {parts['gdsai']:+.3f}  "
            f"{time.time() - t:.0f} s", flush=True)
    return rows


def limit(rows, drop=1.353):
    """95% one-sided upper limit: where the profile, after its maximum, first falls `drop` below it (interpolated)."""
    x = np.array([r["x"] for r in rows])
    y = np.array([r["lnL"] for r in rows])
    k = int(np.argmax(y))
    for j in range(k + 1, len(x)):
        if y[j] < y[k] - drop:
            return float(np.interp(y[k] - drop, [y[j], y[j - 1]], [x[j], x[j - 1]])), float(x[k])
    return float("nan"), float(x[k])


def mcmc(Fi, th_best, which="mu", n_walkers=48, n_steps=3000, burn=1000, seed=1, log=print, path=None):
    """Posterior sample with emcee (affine-invariant ensemble), flat priors on every parameter inside its bounds
    (flat in mu and mu_d, so upper limits are not pulled down by a log prior), plus the distance and density-correction
    priors of Fit.lnl. The other dark component is held at zero. Walkers start in a small ball around th_best.
    path: HDF5 file in which every step is saved (emcee HDFBackend); if it already holds steps, the run resumes from
    the last one and adds only the steps still missing (so an interrupted run loses nothing).
    Returns (chain after burn-in (samples, parameters) over the free parameters, their indices, acceptance, tau)."""
    import emcee
    fix = {IX["mu_d" if which == "mu" else "mu"]: 0.0}
    free = np.array([i for i in range(len(PAR)) if i not in fix])
    base = th_best.copy()
    for i, v in fix.items():
        base[i] = v

    def lp(z):
        th = base.copy()
        th[free] = z
        f = Fi.lnl(th)
        return f if np.isfinite(f) else -np.inf

    rng = np.random.default_rng(seed)
    p0 = base[free] + 1e-3 * np.minimum(HI - LO, 2.0)[free] * rng.standard_normal((n_walkers, len(free)))
    p0 = np.clip(p0, LO[free] + 1e-9, HI[free] - 1e-9)
    backend = None
    done = 0
    if path is not None:
        backend = emcee.backends.HDFBackend(path)
        try:
            done = backend.iteration
        except (OSError, KeyError, AttributeError):
            done = 0
        if done == 0:
            backend.reset(n_walkers, len(free))
        else:
            p0 = backend.get_last_sample()  # resume from the last saved position
            log(f"  resuming from step {done} saved in {path}", flush=True)
    S = emcee.EnsembleSampler(n_walkers, len(free), lp, backend=backend)
    t = time.time()
    for k, _ in enumerate(S.sample(p0, iterations=max(n_steps - done, 0)), start=done):
        if (k + 1) % 500 == 0:
            ch = S.get_chain()[k // 2:, :, list(free).index(IX[which])].ravel()
            log(f"  step {k + 1}: acceptance {np.mean(S.acceptance_fraction):.2f}, {which} median "
                f"{np.median(ch):.4f} 95% {np.quantile(ch, 0.95):.4f}  {time.time() - t:.0f} s", flush=True)
    try:
        tau = S.get_autocorr_time(discard=burn, quiet=True)
    except Exception:
        tau = np.full(len(free), np.nan)
    return S.get_chain(discard=burn, flat=True), free, float(np.mean(S.acceptance_fraction)), tau


DM_GRID = (0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0, 1.5)  # dark matter / stellar mass
MU_GRID = (0.0, 0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.02, 0.025, 0.03, 0.04)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["profile", "timing", "mcmc"])
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("tag")
    ap.add_argument("--which", default="mu", choices=["mu", "mu_d"])
    ap.add_argument("--starts", type=int, default=4)
    ap.add_argument("--other-free", action="store_true", help="let the other dark component vary too")
    ap.add_argument("--ad", type=float, default=None,
                    help="fix the dark component's Plummer scale [arcmin] (dark matter at large radius: 10, 30, 100)")
    a = ap.parse_args()
    t0 = time.time()
    Lk = Fit(a.tag)
    print(f"{a.tag}: loaded in {time.time() - t0:.1f} s; truth {Lk.truth}", flush=True)
    if a.mode == "timing":
        Lk.lnl(X0)
        t = time.perf_counter()
        for _ in range(50):
            Lk.lnl(X0)
        print(f"one likelihood {1e3 * (time.perf_counter() - t) / 50:.1f} ms; parts {Lk.lnl(X0, full=True)}")
        t = time.time()
        f, th = maximise(Lk, X0, {IX["mu"]: 0.0, IX["mu_d"]: 0.0})
        print(f"one maximisation {time.time() - t:.1f} s ({Lk.n_eval} evaluations): lnL {f:.2f}")
        print({n: round(float(v), 3) for n, v in zip(NAMES, th)})
        return
    if a.mode == "mcmc":
        # start from the best point of this data set's profile
        pr = json.load(open(OUT.format(a.tag, a.which)))
        best = max(pr["rows"], key=lambda r: r["lnL"])
        chain, free, acc, tau = mcmc(Lk, np.array(best["theta"]), a.which, n_steps=a.steps,
                                     burn=a.steps // 3, path=OUT.format(a.tag, a.which + "_mcmc").replace(".json", ".h5"))
        k = list(free).index(IX[a.which])
        x = chain[:, k]
        q = {f"q{p}": float(np.quantile(x, p / 100)) for p in (2.5, 16, 50, 84, 95, 97.5)}
        summ = {NAMES[i]: [float(np.quantile(chain[:, j], v)) for v in (0.16, 0.5, 0.84)] for j, i in enumerate(free)}
        print(f"{a.which}: {q}; acceptance {acc:.2f}; max autocorrelation {np.nanmax(tau):.0f} steps; "
              f"truth {Lk.truth}; total {time.time() - t0:.0f} s")
        np.save(OUT.format(a.tag, a.which + "_chain").replace(".json", ".npy"), chain[:: 10].astype(np.float32))
        json.dump(dict(quantiles=q, summary=summ, acceptance=acc, tau=np.asarray(tau).tolist(), truth=Lk.truth,
                       free=[NAMES[i] for i in free]),
                  open(OUT.format(a.tag, a.which + "_mcmc"), "w"), indent=1)
        return
    if a.which == "mu":
        grid = MU_GRID
    elif a.ad is None:
        grid = (0, .01, .02, .04, .06, .08, .1, .15, .2)
    else:
        grid = DM_GRID
    ex = {IX["lnad"]: np.log(a.ad)} if a.ad is not None else None
    rows = profile(Lk, a.which, grid, n_start=a.starts, other_free=a.other_free, extra_fixed=ex)
    lim, best = limit(rows)
    print(f"{a.which}: best {best}, 95% upper limit {lim:.4f}; truth {Lk.truth}; total {time.time() - t0:.0f} s")
    json.dump(dict(rows=rows, limit=lim, best=best, truth=Lk.truth, names=NAMES),
              open(OUT.format(a.tag, a.which + ('_both' if a.other_free else '') + (f'_a{a.ad:g}' if a.ad else '')), "w"), indent=1)


if __name__ == "__main__":
    main()
