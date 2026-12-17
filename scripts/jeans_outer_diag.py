"""Where does the dark-matter signal at large radius come from? (THEORY §24.2)

The Jeans fit of M4 gains ~19 in ln L from a dark Plummer sphere of scale 30' holding 80% of the stellar mass, almost
all of it in the Gaia proper motions, while fakes without dark matter gain <= 1.2. This script asks, without a model
for the dispersion profile, what the Gaia proper motions themselves say at each radius:

1. Binned dispersions. In radial bins, maximise the likelihood of the stars' proper motions given their positions,
       sum_i ln[ N Sigma(R_i) p_cl(u_i | s_R, s_T) + n b_i ],
   over one (s_R, s_T) per bin, holding the cluster and field amounts (N, n, Sigma, b_i) at the no-dark-matter best fit.
   Errors from the curvature of ln L. Same Gaussian velocity distribution and per-star error covariance as the fit.
2. Error test. Repeat for the stars with the smaller and the larger proper-motion errors (split at the median of
   e_i = sqrt((C_RR + C_TT)/2)). If the reported errors are too small, the large-error half shows a larger dispersion
   than the small-error half, by more where the true dispersion is small (large R). If the excess is real, both agree.
3. Where the gain lies: the per-bin sum of ln L(with dark mass) - ln L(without) at the two profile best fits.

Usage: PYTHONPATH=. .venv/Scripts/python scripts/jeans_outer_diag.py [tag ...]   (default: real fake_0.0_20101)
Writes data/interim/jeans_outer_diag_<tag>.json and the figure r_updates/figures/jeans_outer_dispersion.png.
"""

import json
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import minimize

sys.path.insert(0, "scripts")
from jeans_fit import Fit, IX  # noqa: E402
from gcdf.jeanslike import _pm_stars  # noqa: E402

BINS = np.array([0.3, 1.0, 2.0, 3.5, 5.0, 7.5, 10.0, 14.0, 20.0, 28.0, 40.0])  # arcmin
PROFILE = "data/interim/jeans_{}_mu_d_a30.json"


def model_state(Fi, th):
    """Curves V, per-star ln a_i = ln[Sigma p_cl(u_i)], fitted cluster number N and field number n for parameters th."""
    V, _, _ = Fi._model_part(th)
    L = Fi.L
    lS, lR, lT, _ = V
    la, _, _ = _pm_stars(L.gj, L.ga, L.gu, L.gC, lS, lR, lT)
    G = float(L.Wc @ np.exp(lS))
    L._NN = None
    _, N, w = L._poisson(la, L.gb, G, L.Hc)
    n = (len(la) - N * G) / L.Hc  # stationarity of the field number: sum b/L = H  <=>  n = (n_stars - N G) / H
    return V, la, N, n, w


def bin_fit(Fi, V, N, n, sel):
    """ML (s_R, s_T) [(mas/yr)^2] for the Gaia stars sel, positions and amounts held fixed. Returns values and errors."""
    L = Fi.L
    lS = V[0]
    j, a = L.gj[sel], L.ga[sel]
    u, C, b = L.gu[sel], L.gC[sel], L.gb[sel]
    lSi = (1 - a) * lS[j] + a * lS[j + 1]
    nb = n * b

    def nll(p):
        sR, sT = np.exp(p)
        A, B, Cc = sR + C[:, 0], C[:, 1], sT + C[:, 2]
        det = A * Cc - B * B
        q = (Cc * u[:, 0] ** 2 - 2 * B * u[:, 0] * u[:, 1] + A * u[:, 1] ** 2) / det
        lp = lSi - 0.5 * q - 0.5 * np.log(det) - np.log(2 * np.pi)
        return -np.sum(np.logaddexp(np.log(N) + lp, np.log(nb + 1e-300)))

    p0 = np.array([np.log(0.05), np.log(0.05)])
    r = minimize(nll, p0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-4))
    # curvature in ln s -> error of s
    h = 1e-3
    H = np.zeros((2, 2))
    for k in range(2):
        for l in range(2):
            e = np.eye(2)
            H[k, l] = (nll(r.x + h * e[k] + h * e[l]) - nll(r.x + h * e[k] - h * e[l])
                       - nll(r.x - h * e[k] + h * e[l]) + nll(r.x - h * e[k] - h * e[l])) / (4 * h * h)
    cov = np.linalg.inv(H)
    s = np.exp(r.x)
    return s, s * np.sqrt(np.diag(cov))


def diag(tag):
    Fi = Fit(tag)
    pr = json.load(open(PROFILE.format(tag)))
    row0 = pr["rows"][0]
    rowb = max(pr["rows"], key=lambda r: r["lnL"])
    th0, thb = np.array(row0["theta"]), np.array(rowb["theta"])
    V0, la0, N0, n0, w0 = model_state(Fi, th0)
    Vb, lab, Nb, nb, _ = model_state(Fi, thb)
    L = Fi.L
    R = Fi.J.R[L.gj] * np.exp(L.ga * np.log(Fi.J.R[L.gj + 1] / Fi.J.R[L.gj]))  # star radius from its grid weights
    lt0 = np.log(N0 * np.exp(la0) + n0 * L.gb)
    ltb = np.log(Nb * np.exp(lab) + nb * L.gb)
    e = np.sqrt(0.5 * (L.gC[:, 0] + L.gC[:, 2]))
    emed = np.median(e[w0 > 0.5])
    out = dict(tag=tag, mu_d_best=rowb["x"], gain=rowb["lnL"] - row0["lnL"], e_median=float(emed), bins=[])
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        sel = (R >= lo) & (R < hi)
        rb = dict(R_lo=lo, R_hi=hi, n_members=float(w0[sel].sum()), dlnL_gaia=float(np.sum(ltb[sel] - lt0[sel])))
        for name, s2 in (("all", sel), ("small_err", sel & (e < emed)), ("large_err", sel & (e >= emed))):
            if w0[s2].sum() < 15:
                continue
            s, es = bin_fit(Fi, V0, N0, n0, s2)
            rb[name] = dict(sR=float(s[0]), sT=float(s[1]), esR=float(es[0]), esT=float(es[1]),
                            members=float(w0[s2].sum()))
        out["bins"].append(rb)
        a = rb.get("all", {})
        print(f"{tag} {lo:5.1f}-{hi:5.1f}': members {rb['n_members']:7.1f} dlnL {rb['dlnL_gaia']:+6.2f}  "
              + "  ".join(f"{k}: sR {rb[k]['sR']**.5:.3f} sT {rb[k]['sT']**.5:.3f}" for k in ("all", "small_err", "large_err") if k in rb),
              flush=True)
    out["curves"] = dict(R=Fi.J.R.tolist(), sR0=np.exp(V0[1]).tolist(), sT0=np.exp(V0[2]).tolist(),
                         sRb=np.exp(Vb[1]).tolist(), sTb=np.exp(Vb[2]).tolist())
    json.dump(out, open(f"data/interim/jeans_outer_diag_{tag}.json", "w"), indent=1)
    return out


def plot(res):
    """One column per data set: radial (top) and tangential (bottom) proper-motion dispersion against radius."""
    fig, axs = plt.subplots(2, len(res), figsize=(5.2 * len(res), 7.2), sharex=True, squeeze=False)
    for c, o in enumerate(res):
        cv = {k: np.array(v) for k, v in o["curves"].items()}
        for r, (comp, lab) in enumerate((("sR", "radial"), ("sT", "tangential"))):
            ax = axs[r, c]
            ax.plot(cv["R"], np.sqrt(cv[comp + "0"]), color="0.3", lw=2, label="Jeans fit, no dark matter")
            ax.plot(cv["R"], np.sqrt(cv[comp + "b"]), color="#c0504d", lw=2, ls="--",
                    label=f"Jeans fit, dark mass {o['mu_d_best']:.0%} of M* (scale 30')")
            for k, (name, col, dx) in enumerate((("all", "k", 1.0), ("small_err", "#3a6ea5", 0.95),
                                                 ("large_err", "#e69f00", 1.05))):
                Rm, y, ey = [], [], []
                for b in o["bins"]:
                    if name in b:
                        Rm.append(np.sqrt(b["R_lo"] * b["R_hi"]) * dx)
                        s, es = b[name][comp], b[name]["e" + comp]
                        y.append(np.sqrt(s))
                        ey.append(0.5 * es / np.sqrt(s))
                lbl = {"all": "binned, all stars", "small_err": f"binned, errors < {o['e_median']:.2f} mas/yr",
                       "large_err": "binned, larger errors"}[name]
                ax.errorbar(Rm, y, ey, fmt="o" if name == "all" else "s", ms=5 if name == "all" else 3.5,
                            color=col, capsize=2, lw=1, label=lbl)
            ax.set_xscale("log")
            ax.set_xlim(0.25, 45)
            ax.set_ylim(0, None)
            ax.set_ylabel(f"{lab} PM dispersion [mas/yr]")
            if r == 0:
                ax.set_title(f"{'M4' if o['tag'] == 'real' else 'fake cluster ' + o['tag']}: "
                             f"dark mass gains {o['gain']:.1f} in ln L")
            ax.grid(alpha=0.25)
        axs[1, c].set_xlabel("projected radius R [arcmin]")
    axs[0, 0].legend(fontsize=7.5, loc="lower left")
    fig.suptitle("Gaia proper-motion dispersions at large radius: model-free bins against the Jeans fits", y=0.995)
    fig.tight_layout()
    fig.savefig("r_updates/figures/jeans_outer_dispersion.png", dpi=130)
    print("figure r_updates/figures/jeans_outer_dispersion.png")


if __name__ == "__main__":
    tags = sys.argv[1:] or ["real", "fake_0.0_20101"]
    plot([diag(t) for t in tags])
