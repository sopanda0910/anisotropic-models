"""Residuals of finished per-star fits against radius (called by fit_star_diag.py --fitted).

Nothing is refitted: scales and error parameters are read from the fit_star.py CSV, and the
stored lnL must be reproduced before anything else is computed.

Velocities. In each radial ring the model's own velocity distribution is stretched by free
factors and refitted to the stars of that ring:

    lam = (dispersion the stars need) / (dispersion of the model),      lam = 1: the model fits.

Stretching is exact: p(u; lam) = p_model(u / lam; C / lam^2) / lam for each component. PM rings
have one factor for each of the radial and tangential components, LOS rings have one. Star
errors, field stars (one cluster fraction per ring), LOS outliers and mass groups are treated
as in the fit. Every ring is done with two sets of error scales:
    fitted      the best-fit values (a fitted error scale can hide a real excess of dispersion)
    reference   s_hst = 1.1 (HST-Gaia cross-match), s_gaia = s_los = 1, c_gaia = 0
r0, v0 and d stay at the fitted values in both.

Star counts. Observed and predicted numbers of Gaia stars per ring (cluster + field, with
completeness), per mass group and summed.

Per-ring lnL differences are not used: with star counts in the likelihood each Gaia star
carries ln(surface density), and such differences cancel between rings.

Usage:
  PYTHONPATH=. .venv/Scripts/python scripts/fit_star_diag.py NGC6121 --fitted --tag v2
      --models '[["King","king",{"W0":4.5,"g":2.25}],["Multi-mass","multimass",{"W0":3.5,"g":2.5,"delta":0.2}]]'
  --selftest [--seed n]   replace the velocities by draws from the first model (expect lam = 1 for it)
Output: figures/fitstar/<cluster>_residuals_<tag>.png, data/interim/<cluster>_residuals_<tag>.csv
"""
import os
import sys
import json
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from gcdf import likelihood as LK
from fit_star import build, tables_for

REFERENCE = dict(s_gaia=1.0, c_gaia=0.0, s_hst=1.1, s_los=1.0, s_los_g4=1.0)
N_RING = dict(hst=6, gaia=10, los=8)


# --------------------------------------------------------------------------- stretched model densities
def pc_pm(g, i, lam):
    """Probability density of proper motions i with the model stretched by lam = (radial, tangential)."""
    lR, lT = lam
    s = dict(u=g["u"][i] / np.array([lR, lT]), C=g["C"][i] / np.array([lR * lR, lR * lT, lT * lT]))
    return LK._pm_fast(g["T"], g["Rm"][i], s, 1.0, 0.0, g["k"], False)[:, 0] / (lR * lT)


def pc_los(g, i, lam):
    """The same for line-of-sight velocities, including the outlier part."""
    T, u, var = g["T"], g["u"][i], g["C"][i]
    lRm = np.log(np.maximum(g["Rm"][i], 1e-300))
    pc = LK.FL.los_kernel(T.los, T.V, np.log(T.R), g["k"], lRm, u / lam, var / lam**2, 0.0)[:, 0] / lam
    so2 = g["v_out"] ** 2 + var
    return (1 - g["f_out"]) * pc + g["f_out"] * np.exp(-0.5 * u * u / so2) / np.sqrt(2 * np.pi * so2)


def star_terms(T, data, best, reference):
    """{parent set: [one dict of per-star inputs per mass group]}, errors already scaled."""
    e = dict(LK.DEFAULT_ERR, **{k: v for k, v in best.items() if k in LK.ERR_KEYS})
    if reference:
        e.update(REFERENCE)
    out = {}
    for key, s in data.sets.items():
        g = dict(key=key, T=LK._table(T, key), R=s["R"], Rm=s["R"] / best["r0"], kind=s["kind"],
                 comp=s.get("comp", 0), u=s["u"])
        if s["kind"] == "pm":
            tag = LK._err_tag(key, s)
            sc = np.full(len(s["R"]), e[f"s_{tag}"])
            if tag == "gaia":
                sc = sc * (1 + e["c_gaia"] * np.exp(-s["R"] / e["R_gaia"]))
            fl = e[f"f_{tag}"]
            g.update(C=s["C"] * sc[:, None] ** 2 + np.array([fl**2, 0, fl**2]), k=LK.K_PM * best["d"] / best["v0"],
                     lf=LK._field_fast(s, sc, fl)[:, 0] if "field" in s else s["logLf"])
        else:
            s4 = e["s_los"] if e["s_los_g4"] is None else e["s_los_g4"]
            var = np.where(s["src"] == "G4", s4, e["s_los"]) ** 2 * s["C"] + e["f_los"] ** 2
            u = s["u"] - e["dv_los"]
            sf2 = s["vfield"] ** 2 + var
            g.update(u=u, C=var, k=1 / best["v0"], f_out=e["f_out_los"], v_out=e["v_out_los"],
                     lf=-0.5 * u * u / sf2 - 0.5 * np.log(2 * np.pi * sf2))
        out.setdefault(s.get("parent", key), []).append(g)
    return out


def fit_ring(groups, masks):
    """ML stretch factors of one ring over all mass groups, with a common cluster fraction.
    gain = ln L(best lam) - ln L(lam = 1). sig_model: model dispersion averaged over the
    ring's stars [mas/yr or km/s]. lnTR: ln of sigma_T/sigma_R relative to the model."""
    pm = groups[0]["kind"] == "pm"
    G = [(g, np.where(m)[0]) for g, m in zip(groups, masks) if m.any()]
    lf = np.concatenate([g["lf"][i] for g, i in G])
    cell = np.zeros(len(lf), int)

    def nll(x):
        if np.any(np.abs(x) > 1.5):
            return 1e10
        lam = np.exp(x)
        p = np.concatenate([pc_pm(g, i, lam) if pm else pc_los(g, i, lam[0]) for g, i in G])
        return -LK._profile_eta(np.log(np.maximum(p, 1e-300)), lf, cell, 1)[0]

    n = 2 if pm else 1
    simplex = np.vstack([np.zeros(n), 0.08 * np.eye(n)])
    r = minimize(nll, np.zeros(n), method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-4, initial_simplex=simplex))
    I = 0.02 * np.eye(n)
    H = np.array([[nll(r.x + a + b) - nll(r.x + a - b) - nll(r.x - a + b) + nll(r.x - a - b) for b in I]
                  for a in I]) / (4 * 0.02**2)
    V = np.linalg.inv(H)
    lam = np.exp(r.x)
    s2 = np.zeros(n)
    for g, i in G:
        T = g["T"]
        lR = np.log(np.clip(g["Rm"][i], T.R[0], T.R[-1]))
        s2 += [np.interp(lR, np.log(T.R), T.mom[a]).sum() / g["k"] ** 2 for a in (("sR2", "sT2") if pm else ("sz2",))]
    out = dict(n=len(lf), R=float(np.median(np.concatenate([g["R"][i] for g, i in G]))),
               sig_model=float(np.sqrt(np.mean(s2 / len(lf)))), gain=nll(np.zeros(n)) - r.fun)
    w = np.ones(n) / n
    out["lam"] = float(np.exp(w @ r.x))
    out["e_lam"] = out["lam"] * float(np.sqrt(w @ V @ w))
    if pm:
        c = np.array([-1.0, 1.0])
        out.update(lam_R=lam[0], lam_T=lam[1], e_lam_R=lam[0] * V[0, 0] ** 0.5, e_lam_T=lam[1] * V[1, 1] ** 0.5,
                   lnTR=float(c @ r.x), e_lnTR=float(np.sqrt(c @ V @ c)))
    return out


def ring_edges(parent, R):
    """Ring edges [arcmin]: logarithmic for Gaia, equal numbers of stars for HST and LOS."""
    n = N_RING[parent]
    if parent == "gaia":           # log rings: most Gaia stars are field stars far out
        e = np.geomspace(R.min(), R.max(), n + 1)
    else:                          # equal numbers of stars
        e = np.quantile(R, np.linspace(0, 1, n + 1))
    e[-1] *= 1.0001
    return e


def velocity_rows(T, data, best, label):
    """Data/model dispersion ratio in each ring, for the whole set and for each mass group."""
    rows = []
    for errs in ("fitted", "reference"):
        for parent, gr in star_terms(T, data, best, errs == "reference").items():
            base = dict(model=label, errors=errs, set=parent)
            e = ring_edges(parent, np.concatenate([g["R"] for g in gr]))
            for lo, hi in zip(e[:-1], e[1:]):
                masks = [(g["R"] >= lo) & (g["R"] < hi) for g in gr]
                if sum(m.sum() for m in masks) >= 30:
                    rows.append(dict(base, group="ring", **fit_ring(gr, masks)))
            full = [np.ones(len(g["R"]), bool) for g in gr]
            rows.append(dict(base, group="all", **fit_ring(gr, full)))
            for g, m in zip(gr, full):
                if len(m) >= 100:
                    rows.append(dict(base, group=f"mass{g['comp']}", **fit_ring([g], [m])))
    return rows


def count_rows(T, data, best, label, n_ring=14):
    """Observed and predicted Gaia star counts per ring, per mass group and summed."""
    err = {k: v for k, v in best.items() if k in LK.ERR_KEYS}
    qs = LK.loglike(T, data, best["r0"], best["v0"], best["d"], err, return_q=True)[2]
    keys = [k for k, s in data.sets.items() if s.get("pos") is not None]
    pos = data.sets[keys[0]]["pos"]
    e = np.geomspace(pos["Rmin"], pos["Rmax"], n_ring + 1)
    rows = []
    for lo, hi in zip(e[:-1], e[1:]):
        x = np.geomspace(lo, hi, 100)
        tot = np.zeros(3)
        for k in keys:
            s = data.sets[k]
            w = LK._completeness_at(s["pos"], x) * 2 * np.pi * x * x
            N, nf = qs[k + "_counts"]
            v = np.array([np.sum((s["R"] >= lo) & (s["R"] < hi)),
                          N * np.trapezoid(w * LK.sigma_shape(LK._table(T, k), x, best["r0"]), np.log(x)),
                          nf * np.trapezoid(w, np.log(x))])
            tot += v
            rows.append((k, v, lo, hi))
        rows.append(("all", tot, lo, hi))
    return [dict(model=label, errors="fitted", set="counts", group=k, R=np.sqrt(lo * hi), n=v[0], n_cluster=v[1], n_field=v[2],
                 pull=(v[0] - v[1] - v[2]) / np.sqrt(v[1] + v[2])) for k, v, lo, hi in rows]


# --------------------------------------------------------------------------- self-test
def draw_velocities(T, data, best, rng):
    """Replace every velocity by a cluster member drawn from the model tables, with the fitted errors."""
    for gr in star_terms(T, data, best, False).values():
        for g in gr:
            t = g["T"]
            j, w, _ = LK._node_weights(g["Rm"], t.R)
            node = np.where(rng.random(len(w)) < w, j + 1, j)
            v = np.zeros_like(g["u"])
            for nd in np.unique(node):
                i = np.where(node == nd)[0]
                c, h = t.centres(nd), 2 * t.V[nd] / t.n
                if g["kind"] == "pm":
                    q = rng.choice(t.n**2, size=len(i), p=t.pm[nd].ravel() / t.pm[nd].sum())
                    x = np.stack([c[q // t.n], c[q % t.n]], 1)
                else:
                    x = c[rng.choice(t.n, size=len(i), p=t.los[nd] / t.los[nd].sum())]
                v[i] = (x + rng.normal(size=x.shape) * h / 12**0.5) / g["k"]
            z = rng.normal(size=v.shape)
            if g["kind"] == "pm":
                a, b, c = g["C"].T
                v += np.stack([np.sqrt(a) * z[:, 0], b / np.sqrt(a) * z[:, 0] + np.sqrt(c - b * b / a) * z[:, 1]], 1)
            else:
                v += np.sqrt(g["C"]) * z + best["dv_los"]
            data.sets[g["key"]] = dict(data.sets[g["key"]], u=v)
    return data


# --------------------------------------------------------------------------- figure
def plot(df, title, path):
    """Data/model ratio against radius: dispersions with both error scales, and Gaia counts."""
    ink, mute, line = "#0b0b0b", "#52514e", "#e1e0d9"
    style = dict(hst=("#eb6834", "s", "HST proper motions"), gaia=("#2a78d6", "o", "Gaia proper motions"),
                 los=("#1baf7a", "^", "Line-of-sight velocities"))
    models = list(dict.fromkeys(df.model))
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": mute, "axes.labelcolor": ink, "xtick.color": mute, "ytick.color": mute})
    fig, ax = plt.subplots(3, len(models), figsize=(5.6 * len(models), 10), sharex=True, squeeze=False)
    x = df[df.group == "ring"]
    lo, hi = np.nanquantile(x.lam - x.e_lam, 0.02) - 0.03, np.nanquantile(x.lam + x.e_lam, 0.98) + 0.03
    kw = dict(ls="none", ms=6.5, elinewidth=1.4, mec="white", mew=0.7)
    for j, m in enumerate(models):
        for i, er in enumerate(("fitted", "reference")):
            for s, (c, mk, nm) in style.items():
                y = x[(x.model == m) & (x.errors == er) & (x["set"] == s)]
                ax[i, j].errorbar(y.R, y.lam, y.e_lam, marker=mk, color=c, label=nm, **kw)
            ax[i, j].set_ylim(lo, hi)
            ax[i, j].set_title(f"{m}: dispersion, {er} error scales", color=ink, fontsize=10, loc="left")
        y = df[(df.model == m) & (df["set"] == "counts") & (df.group == "all")]
        p = y.n_cluster + y.n_field
        ax[2, j].errorbar(y.R, y.n / p, np.sqrt(y.n) / p, marker="o", color=style["gaia"][0], **kw)
        ax[2, j].set_title(f"{m}: Gaia star counts", color=ink, fontsize=10, loc="left")
        ax[2, j].set_xlabel("Projected radius [arcmin]")
    for a in ax.ravel():
        a.axhline(1, color=mute, lw=1, zorder=0)
        a.set_xscale("log")
        a.grid(color=line, lw=0.6)
        a.set_axisbelow(True)
        a.spines[["top", "right"]].set_visible(False)
    yl = [f(a.get_ylim()[k] for a in ax[2]) for k, f in ((0, min), (1, max))]
    for a in ax[2]:
        a.set_ylim(*yl)
    for i in range(3):
        ax[i, 0].set_ylabel("Data / model")
    ax[0, 0].legend(frameon=False, fontsize=8, labelcolor=ink)
    fig.suptitle(f"{title}: residuals of the per-star fits (1 = model matches the data)", color=ink, x=0.02, ha="left")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    print("wrote", path)


def main(argv):
    """Compare stored fits with the stars, or run the self-test on simulated data."""
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--fitted", action="store_true")
    ap.add_argument("--models", required=True, help='JSON [["label", "family", {shape}], ...]')
    ap.add_argument("--tag", default="", help="tag of the fit_star CSV")
    ap.add_argument("--rfrac", type=float, default=1.0)
    ap.add_argument("--allow-mismatch", action="store_true",
                    help="continue if the stored lnL is not reproduced (data or code changed since the fit)")
    ap.add_argument("--out-tag", default=None, help="tag of the output files (default: --tag)")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    data0 = LK.load_stars(a.name, positions=True, R_max_frac_rt=a.rfrac)
    cl = data0.params["gaia_name"]
    rows, mock = [], None
    for label, fam, par in json.loads(a.models):
        stem = f"{cl}_fitstar_{fam}" + (f"_{a.tag}" if a.tag else "")
        fit = pd.read_csv(os.path.join(ROOT, "data", "interim", stem + ".csv"))
        for k, v in par.items():
            fit = fit[np.isclose(fit[k], v)]
        assert len(fit) == 1, f"{label}: {len(fit)} stored fits match {par}"
        fit = fit.iloc[0]
        best = {k: float(fit[k]) for k in ("r0", "v0", "d") + LK.ERR_KEYS if k in fit and np.isfinite(fit[k])}
        T, data, _, _ = tables_for(fam, build(fam, par), data0, a.name, True)
        tot = LK.loglike(T, data, best["r0"], best["v0"], best["d"], {k: v for k, v in best.items() if k in LK.ERR_KEYS})
        tot += LK.log_prior(best, json.loads(fit["opts"])["priors"])
        print(f"{label} {par}: lnL {tot:.3f}, stored {fit['lnL']:.3f}", flush=True)
        if abs(tot - fit["lnL"]) > 0.05:
            assert a.allow_mismatch, "stored fit not reproduced"
            print("  WARNING: the stored fit was made with other data or code; its parameters are not a best fit here")
        if a.selftest:
            mock = mock or draw_velocities(T, data, best, np.random.default_rng(a.seed))
            data = mock
        else:
            rows += count_rows(T, data, best, label)
        rows += velocity_rows(T, data, best, label)
    df = pd.DataFrame(rows)
    tag = (a.out_tag or a.tag or "fit") + (f"_selftest{a.seed}" if a.selftest else "")
    v = df[df["set"] != "counts"]
    print(v[["model", "errors", "set", "group", "n", "R", "sig_model", "lam", "e_lam", "lnTR", "e_lnTR", "gain"]].round(3).to_string())
    for (m, er, st), x in v[v.group == "ring"].groupby(["model", "errors", "set"]):
        s = f"chi2 {m:11s} {er:9s} {st:4s} lam = 1: {np.sum(((x.lam - 1) / x.e_lam) ** 2):7.1f} / {len(x)} rings"
        if st != "los":
            s += f";  T/R as in the model: {np.sum((x.lnTR / x.e_lnTR) ** 2):6.1f}"
        print(s)
    out = os.path.join(ROOT, "data", "interim", f"{cl}_residuals_{tag}.csv")
    df.to_csv(out, index=False)
    print("wrote", out)
    if not a.selftest:
        c = df[df["set"] == "counts"]
        print(c[c.group == "all"][["model", "R", "n", "n_cluster", "n_field", "pull"]].round(1).to_string())
        print("chi2 of the counts (14 rings):\n", c.groupby(["model", "group"]).pull.apply(lambda p: round(float(np.sum(p**2)), 1)).to_string())
        fig = os.path.join(ROOT, "figures", "fitstar")
        os.makedirs(fig, exist_ok=True)
        plot(df, data0.params["display"], os.path.join(fig, f"{cl}_residuals_{tag}.png"))
