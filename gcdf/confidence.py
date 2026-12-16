"""Confidence intervals and classes of acceptable models (THEORY §18).

1. Continuous parameters at a fixed model shape: sandwich covariance (T.41)
       Cov = H^-1 J H^-1,  H = -d2 l / dtheta2 (total log posterior),
       J = sum_i g_i g_i^T + J_prior,
   with g_i the gradient of star i's log-likelihood. A Gaussian prior is an outside measurement
   with its own scatter, so it enters J as well as H: J_prior = diag[(dtheta/dx)^2 / sd^2].
   Without it a prior-dominated parameter gets a spuriously tiny error. Valid when the model is
   imperfect (J != H); H^-1 alone is the usual Fisher ellipsoid. Coordinates are those
   optimised by gcdf.likelihood.fit_scales (log for positive parameters, see ParamSpace).
   In mocks (2026-12-12) both H^-1 and the sandwich were still too small for r0, because
   lnL(r0) is not exactly quadratic; J^-1 was close to the true scatter. The quoted error `se`
   is therefore the largest of the three until mocks show that a smaller one is safe.
2. Discrete shapes (W0, g, delta, anisotropy, M_bh, ...): paired per-star comparison (T.42)
       d_i = l_i(A) - l_i(B),  DeltalnL = sum d_i,  SE = sqrt(N var d_i).
   For neighbouring shapes a model n_sigma away has DeltalnL = n_sigma SE / 2 (T.43), so the
   class at n_sigma is DeltalnL < (n_sigma / 2) SE: 1 SE for 2 sigma, NOT 2 SE (which is 4
   sigma). For unrelated families DeltalnL / SE is instead Vuong's (1989) z; reported apart.

Per-star log-likelihoods: per_star_vector. The positional (star-count) term has a global part
(-N G - n H) with no per-star split; it is shared equally among that set's stars. Priors (the
distance prior, error-scale priors) enter H, J and the totals but not the per-star vectors.
"""
import json
import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

from . import likelihood as LK

# finite-difference steps in optimisation coordinates (log-parameters: relative steps)
STEP = dict(dv_los=0.02, dx=0.2, dy=0.2)
STEP_LOG = 2e-3


# --------------------------------------------------------------------------- per-star terms
def per_star_vector(T, data, par, d_prior=True, priors=None):
    """Per-star log-likelihood terms at parameters `par` (dict as returned by fit_scales).
    Multi-mass subsets ('<set>@<j>') are reassembled in the parent set's original order, so
    vectors of different models (single- or multi-mass) refer to the same stars in the same
    order. The data-only constant from splitting the star counts is removed, so `total` differs
    from loglike for split data. Returns dict(ell (N,), parent (N,) set names, R (N,), total (incl. priors))."""
    ps_store = {}
    tot = LK.loglike(T, data, par["r0"], par["v0"], par["d"], LK.ParamSpace.err(par),
                     d_prior=d_prior, per_star=ps_store)
    tot += LK.log_prior(par, priors)
    n_parent = {}
    for key, s in data.sets.items():
        n_parent[s.get("parent", key)] = n_parent.get(s.get("parent", key), 0) + len(s["R"])
    pieces = {}
    for key, s in data.sets.items():
        v = np.array(ps_store[key], float)
        g = ps_store.get(key + "_global")
        if g is not None:
            v = v + g / len(v)
        parent = s.get("parent", key)
        if g is not None:
            # separate star counts per mass group add the data-only constant
            # sum_j n_j ln(n_j / N) to the extended likelihood; remove it (0 if unsplit)
            c = -np.log(len(v) / n_parent[parent])
            v = v + c
            tot += c * len(v)
        idx = s.get("idx", np.arange(len(v)))
        pieces.setdefault(parent, []).append((idx, v, s["R"]))
    ell, lab, RR = [], [], []
    for parent in sorted(pieces):
        n = sum(len(i) for i, _, _ in pieces[parent])
        a, r = np.full(n, np.nan), np.full(n, np.nan)
        for idx, v, R in pieces[parent]:
            a[idx], r[idx] = v, R
        assert np.isfinite(a).all(), f"per-star vector of {parent} incomplete"
        ell.append(a); RR.append(r); lab.append(np.full(n, parent))
    return dict(ell=np.concatenate(ell), parent=np.concatenate(lab), R=np.concatenate(RR), total=float(tot))


# --------------------------------------------------------------------------- sandwich
def _steps(keys):
    return np.array([STEP_LOG if k in LK.LOG_KEYS else STEP.get(k, 1e-3) for k in keys])


def _prior_information(ps, par, data, priors, d_prior):
    """Diagonal information matrix of the Gaussian priors, in optimisation coordinates."""
    sds = {k: sd for k, (_, sd) in (priors or {}).items()}
    info = np.zeros(len(ps.keys))
    for j, k in enumerate(ps.keys):
        jac = par[k] if k in LK.LOG_KEYS else 1.0
        if k in sds:
            info[j] += (jac / sds[k]) ** 2
        if k == "d" and d_prior:
            info[j] += (jac / LK.d_prior_sd(data.params)) ** 2
    return np.diag(info)


def sandwich(T, data, best, free, fixed=None, priors=None, d_prior=True, steps=None):
    """Sandwich covariance (T.41) of the fitted scale/nuisance parameters at `best`.
    free/fixed/priors: as passed to fit_scales. steps: second-derivative steps; default one
    conditional standard deviation 1/sqrt(J_jj) per parameter, wide enough to average over the
    kinks of lnL(r0) at the table nodes (a fixed 0.2% step was dominated by them).
    Cost: 1 + 4p + 2p(p-1) likelihood evaluations (p free parameters; ~180 for p = 9).
    Returns a dict with keys, x (optimisation coordinates), H, J, cov_model (H^-1),
    cov_sandwich, cov_opg (J^-1), h_posdef, and a table (DataFrame) of values and 1-sigma errors
    in natural units (delta method for log coordinates; `se` = the largest of se_model,
    se_sandwich and se_opg), plus the correlation matrix of the sandwich covariance."""
    ps = LK.ParamSpace(data, free, fixed, x0=best)
    keys = ps.keys
    x0 = ps.pack(dict(ps.start, **best))
    hg = _steps(keys)                      # small steps for the per-star gradients
    p = len(keys)

    def ev(x):
        par = ps.unpack(x)
        return per_star_vector(T, ps.data_for(data, par), par, d_prior, priors)

    base = ev(x0)
    F0 = base["total"]
    g = []
    for j in range(p):
        e = np.zeros(p); e[j] = hg[j]
        g.append((ev(x0 + e)["ell"] - ev(x0 - e)["ell"]) / (2 * hg[j]))
    g = np.stack(g, 1)                     # (N, p)
    J = g.T @ g + _prior_information(ps, ps.unpack(x0), data, priors, d_prior)
    if steps is None:
        h = np.maximum(1.0 / np.sqrt(np.maximum(np.diag(J), 1e-300)), hg)
        h = np.array([min(v, 0.2) if k in LK.LOG_KEYS else min(v, 5.0) for k, v in zip(keys, h)])
    else:
        h = np.asarray(steps, float)
    Hs = np.zeros((p, p))
    for j in range(p):
        e = np.zeros(p); e[j] = h[j]
        Hs[j, j] = (ev(x0 + e)["total"] - 2 * F0 + ev(x0 - e)["total"]) / h[j] ** 2
        for k in range(j + 1, p):
            ej = np.zeros(p); ej[j] = h[j]
            ek = np.zeros(p); ek[k] = h[k]
            fpp, fpm = ev(x0 + ej + ek)["total"], ev(x0 + ej - ek)["total"]
            fmp, fmm = ev(x0 - ej + ek)["total"], ev(x0 - ej - ek)["total"]
            Hs[j, k] = Hs[k, j] = (fpp - fpm - fmp + fmm) / (4 * h[j] * h[k])
    H = -Hs
    Hi = np.linalg.inv(H)
    C_sw = Hi @ J @ Hi
    Ji = np.linalg.inv(J) if np.linalg.cond(J) < 1e14 else np.full((p, p), np.nan)
    posdef = bool(np.all(np.linalg.eigvalsh(H) > 0))     # False: not at a maximum; do not use
    par = ps.unpack(x0)
    sd_ = lambda C, j: np.sqrt(C[j, j]) if C[j, j] > 0 else np.nan
    rows = []
    for j, k in enumerate(keys):
        val = par[k]
        jac = val if k in LK.LOG_KEYS else 1.0          # d(natural)/d(coordinate)
        rows.append(dict(param=k, value=val, se_model=jac * sd_(Hi, j),
                         se_sandwich=jac * sd_(C_sw, j), se_opg=jac * sd_(Ji, j)))
    tab = pd.DataFrame(rows)
    tab["se"] = tab[["se_model", "se_sandwich", "se_opg"]].max(axis=1) if posdef else np.nan
    tab["inflation"] = tab.se_sandwich / tab.se_model
    sd = np.sqrt(np.diag(C_sw))
    corr = C_sw / np.outer(sd, sd)
    return dict(keys=keys, x=x0, H=H, J=J, cov_model=Hi, cov_sandwich=C_sw, cov_opg=Ji,
                h_posdef=posdef, table=tab,
                corr=pd.DataFrame(corr, index=keys, columns=keys), total=F0, N=len(base["ell"]))


def profile_check(T, data, res, best, free, fixed=None, priors=None, d_prior=True, ks=(1.0, 2.0)):
    """Is the log-likelihood quadratic? Along each principal axis of H^-1 (res from sandwich
    at `best`, with the same free/fixed/priors), step +-k sigma and compare the actual loss
    2 [l(x0) - l(x)] with the quadratic prediction k^2. Returns a DataFrame (axis, main
    parameter, k, sign, loss, ratio = loss / k^2; ratio ~ 1 where the surface is quadratic)."""
    ps = LK.ParamSpace(data, free, fixed, x0=best)
    w, V = np.linalg.eigh(res["cov_model"])
    rows = []
    for a in range(len(w)):
        for k in ks:
            for sgn in (1, -1):
                x = res["x"] + sgn * k * np.sqrt(max(w[a], 0)) * V[:, a]
                par = ps.unpack(x)
                F = LK.loglike(T, ps.data_for(data, par), par["r0"], par["v0"], par["d"], ps.err(par),
                               d_prior=d_prior) + LK.log_prior(par, priors)
                loss = 2 * (res["total"] - F)
                top = res["keys"][int(np.argmax(np.abs(V[:, a])))]
                rows.append(dict(axis=a, main_param=top, k=k, sign=sgn, loss=loss, ratio=loss / k ** 2))
    return pd.DataFrame(rows)


def save_sandwich(res, path):
    """Write the result of sandwich() as JSON (tables as records, arrays as lists)."""
    out = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in res.items()
           if k not in ("table", "corr")}
    out["table"] = res["table"].to_dict(orient="records")
    out["corr"] = res["corr"].values.tolist()
    with open(path, "w") as f:
        json.dump(out, f, indent=1, default=float)


# --------------------------------------------------------------------------- model classes
def class_sigma(n_sigma=2.0, n_shape=1):
    """Threshold on the distance 2 DeltalnL / SE for the joint n_sigma region of n_shape shape
    parameters: n_sigma itself for one parameter, sqrt(chi2 quantile) for more (n_sigma = 2:
    2.00, 2.49, 2.83, 3.12 for 1, 2, 3, 4 parameters)."""
    return float(np.sqrt(chi2.ppf(2 * norm.cdf(n_sigma) - 1, n_shape)))


def paired_compare(vectors, totals=None, n_sigma=2.0, n_shape=1, by=None):
    """Paired per-star comparison of fitted models (T.42, T.43).
    vectors: {model label: per-star log-likelihood array} (same stars, same order: use
    per_star_vector). totals: {label: total log posterior} (default: sum of the vector; pass
    the totals when priors are included). by: optional array of star group labels (e.g.
    parent set or radial bin) for a per-group breakdown of the difference to the best model.
    n_shape: number of shape parameters varied in the comparison (sets the joint region).
    Returns a DataFrame sorted by total: dlnL (deficit to the best, >= 0), se,
      dist       2 dlnL / se, the distance in sigma for shapes of one family near the best;
      in_class   dist < class_sigma(n_sigma, n_shape), the confidence class;
      z_vuong    dlnL / se, for models of unrelated families;
      undecided  z_vuong < 1.645: the data do not significantly prefer the best over this model
                 (a weaker statement than in_class; do not quote parameter ranges from it);
    and per-group deficits if `by` is given. The best is the best grid point, so deficits are
    too small by whatever a finer grid would gain: use a grid finer than the class."""
    labels = list(vectors)
    N = {len(v) for v in vectors.values()}
    assert len(N) == 1, f"per-star vectors differ in length: {N}"
    tot = {m: (totals[m] if totals and m in totals else float(np.sum(vectors[m]))) for m in labels}
    best = max(labels, key=lambda m: tot[m])
    lim = class_sigma(n_sigma, n_shape)
    rows = []
    for m in labels:
        dd = vectors[best] - vectors[m]
        n = len(dd)
        se = float(np.sqrt(n * np.var(dd, ddof=1))) if m != best else 0.0
        dl = tot[best] - tot[m]
        z = 0.0 if m == best else (dl / se if se > 0 else (0.0 if dl <= 0 else np.inf))
        r = dict(model=m, lnL=tot[m], dlnL=dl, se=se, dist=2 * z, in_class=bool(2 * z < lim),
                 z_vuong=z, undecided=bool(z < 1.645))
        if by is not None:
            for gname in np.unique(by):
                r[f"dlnL_{gname}"] = float(dd[by == gname].sum())
        rows.append(r)
    return pd.DataFrame(rows).sort_values("dlnL").reset_index(drop=True)


def class_ranges(table, shapes):
    """Parameter ranges spanned by the class: table = paired_compare output, shapes =
    DataFrame indexed by model label with the shape-parameter columns."""
    cls = table[table.in_class].model
    sub = shapes.loc[cls]
    return pd.DataFrame(dict(min=sub.min(numeric_only=True), max=sub.max(numeric_only=True),
                             n_models=len(sub)))
