"""Two pre-registered tests on M4 (criteria: PLAN.md, 2026-12-14). The King fit itself is not
refitted; only the strength of each cause is.

Stage `predict` uses only models, mocks drawn at the real star positions and errors, and numbers already
published in PLAN.md (ring excesses, 33 fast stars against 74). Stage `data` applies the statistics to the
real velocities.

OUTSKIRTS. Gaia stars at 6-12' and 12-20', counted in bins of proper-motion speed / v_esc(R) and direction (radial
|v_R| > |v_T|, else tangential). The expected counts of the fitted King model (mocks: cluster + field) are
multiplied by the survival of each cause, found from a 3D sample of the model:
  energy   S = 1 / (1 + (r_E / rc)^4), r_E = reach of a radial orbit of the star's energy: depends on E only
  reach    S = 1 / (1 + (r_apo / rc)^4), r_apo = the star's own apocentre: the same law, but depends on E and L
  stretch  nobody lost; sigma_R, sigma_T multiplied by free factors (descriptive, 2 parameters)
Annulus totals are free. One strength per cause is maximised. T_out = lnL(reach) - lnL(energy).
CORE. HST bright stars, s_hst = 1.1 as reference, 6 rings.
  D_core   ln L(extra dispersion, one factor per ring) - ln L(underestimated errors, one factor per ring)
  S_ext    ln L(best extended dark mass) - ln L(black hole + Bahcall-Wolf cusp); templates from fixed-density
           models (gcdf.mode1), dark Plummer mass of scale a; free amplitude; overall variance level 1 +- 0.05 (prior).
           The cusp joins at GM/sigma0^2, not at the mode1 default M(<r) = 2 M_bh, which in a cored cluster is many times larger.
Usage: PYTHONPATH=. .venv/Scripts/python scripts/hypothesis_tests.py {predict,data} [--shape 4.5,2.25]
"""

import os
import sys
import json
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
from gcdf import likelihood as LK  # noqa: E402
from gcdf.sample import sample  # noqa: E402
from gcdf.mode1 import build_mode1, density_from_mode2, plummer_halo  # noqa: E402
from fit_star import build, tables_for  # noqa: E402
from fit_star_residuals import star_terms, ring_edges, draw_velocities  # noqa: E402
from velocity_map import draw_field  # noqa: E402

KNOWN_LAM = np.array([1.13, 1.11, 1.09, 1.05, 1.03, 1.05])  # PLAN.md, v3 residuals, King 4.5/2.25
KNOWN_FAST = 33
SPEED = np.array([0, 0.3, 0.45, 0.6, 0.75, 0.9, 1.5])
ANN = ((6, 12), (12, 20))
S_REF = 1.1
SCALES = (1.0, 2.0)  # Plummer scale of the dark mass [arcmin]


def setup(shape):
    """Model, table, data and best scales of the stored King fit with (W0, g) = shape."""
    par = dict(zip(("W0", "g"), shape))
    f = pd.read_csv(os.path.join(ROOT, "data/interim/NGC6121_fitstar_king_v3.csv"))
    f = f[np.isclose(f.W0, par["W0"]) & np.isclose(f.g, par["g"])].iloc[0]
    best = {k: float(f[k]) for k in ("r0", "v0", "d") + LK.ERR_KEYS if k in f and np.isfinite(f[k])}
    m = build("king", par)
    T, data, _, _ = tables_for(
        "king", m, LK.load_stars("NGC6121", positions=True, R_max_frac_rt=1.0), "NGC6121", True
    )
    return m, T, data, best


# ------------------------------------------------------------------------------------ outskirts
def hist(R, wR, wT, w):
    """Weighted counts by annulus, speed (in escape speeds) and direction (radial / tangential)."""
    sp, t = np.hypot(wR, wT), 1.0 * (np.abs(wR) <= np.abs(wT))
    return np.stack(
        [
            np.histogram2d(sp[q], t[q], [SPEED, [-0.5, 0.5, 1.5]], weights=w[q])[0]
            for q in ((R >= a) & (R < b) for a, b in ANN)
        ]
    )


class Outskirts:
    """Fast stars in the outskirts, in units of the local escape speed, compared with simulated King data."""
    def __init__(self, m, T, data, best):
        self.m, self.T, self.data, self.best = m, T, data, best
        err = {k: v for k, v in best.items() if k in LK.ERR_KEYS}
        self.qs = LK.loglike(T, data, best["r0"], best["v0"], best["d"], err, return_q=True)[2]
        self.e = dict(LK.DEFAULT_ERR, **err)
        self.keys = [k for k, s in data.sets.items() if s.get("parent", k) == "gaia"]

    def vesc(self, k):
        """Escape speed at each star of set k [mas/yr]."""
        t, s, b = LK._table(self.T, k), self.data.sets[k], self.best
        return (
            np.interp(np.log(s["R"] / b["r0"]), np.log(t.R), t.V, right=np.nan) * b["v0"] / (LK.K_PM * b["d"])
        )

    def hist(self, U, sel=None):
        """counts (annulus, speed bin, radial/tangential)"""
        n = np.zeros((2, len(SPEED) - 1, 2))
        for k in self.keys:
            n += hist(
                self.data.sets[k]["R"],
                *(U[k] / self.vesc(k)[:, None]).T,
                np.ones(len(U[k])) if sel is None else 1.0 * sel[k],
            )
        return n

    def mocks(self, n, rng):
        """n simulated data sets; returns the counts of cluster and of field stars."""
        real = {k: s["u"] for k, s in self.data.sets.items()}
        C, F = [], []
        for _ in range(n):
            mk = draw_velocities(self.T, self.data, self.best, rng)
            u, fld = {}, {}
            for k in self.keys:
                s = self.data.sets[k]
                N, nf = self.qs[k + "_counts"]
                cs = N * LK.sigma_shape(LK._table(self.T, k), s["R"], self.best["r0"])
                fld[k] = rng.random(len(cs)) > cs / (cs + nf * s.get("h", 1.0))
                sc = self.e["s_gaia"] * (1 + self.e["c_gaia"] * np.exp(-s["R"] / self.e["R_gaia"]))
                u[k] = np.where(fld[k][:, None], draw_field(s, sc, self.e["f_gaia"], rng), mk.sets[k]["u"])
            C.append(self.hist(u, {k: ~v for k, v in fld.items()}))
            F.append(self.hist(u, fld))
        for k in self.data.sets:
            self.data.sets[k] = dict(self.data.sets[k], u=real[k])
        return np.array(C), np.array(F)

    def causes(self, rng, N=6_000_000):
        """Fast-star survival (radial, tangential) of each cause, from a 3D sample of the King model."""
        m, b = self.m, self.best
        out = {k: [] for k in ("R", "wR", "wT", "rE", "ra")}
        pot, Emax = m.pot, m.df.E_max
        rg = np.geomspace(1e-3, m.r_t, 20000)
        pg = pot.phi(rg)
        eR = np.concatenate([self.data.sets[k]["R"] for k in self.keys])
        eS = np.concatenate(
            [np.sqrt(0.5 * (self.data.sets[k]["C"][:, 0] + self.data.sets[k]["C"][:, 2])) for k in self.keys]
        )
        eS = eS * self.e["s_gaia"] * (1 + self.e["c_gaia"] * np.exp(-eR / self.e["R_gaia"]))
        for part in range(N // 1_000_000):
            s = sample(m.df, pot, 1_000_000, m.r_t, seed=10 + part)
            R = np.hypot(s["x"], s["y"])
            Ra = R * b["r0"]
            i = (Ra > 6) & (Ra < 20)
            s = {k: v[i] for k, v in s.items()}
            R, Ra = R[i], Ra[i]
            r = np.sqrt(R**2 + s["z"] ** 2)
            v2 = s["vx"] ** 2 + s["vy"] ** 2 + s["vz"] ** 2
            rv = s["x"] * s["vx"] + s["y"] * s["vy"] + s["z"] * s["vz"]
            L2 = np.maximum(r * r * v2 - rv * rv, 0)
            E = 0.5 * v2 + np.interp(np.log(r), np.log(rg), pg)
            lo, hi = r.copy(), np.full(len(r), m.r_t)  # outermost turning point
            for _ in range(40):
                mid = np.sqrt(lo * hi)
                inside = E - np.interp(np.log(mid), np.log(rg), pg) - L2 / (2 * mid**2) > 0
                # between r and r_apo the radial kinetic energy is positive (v_r^2 >= 0 at r)
                lo, hi = np.where(inside, mid, lo), np.where(inside, hi, mid)
            vesc = np.sqrt(2 * (Emax - np.interp(np.log(R), np.log(rg), pg)))
            to = b["v0"] / (LK.K_PM * b["d"])
            j = rng.integers(0, 1 << 30, len(R))
            er = np.zeros(len(R))
            for a, c in ((6, 12), (12, 20)):
                q, p = np.where((Ra >= a) & (Ra < c))[0], eS[(eR >= a) & (eR < c)]
                er[q] = p[j[q] % len(p)]
            z = rng.normal(size=(2, len(R))) * er / to
            out["R"].append(Ra)
            out["rE"].append(np.interp(E, pg, rg) * b["r0"])
            out["ra"].append(lo * b["r0"])
            out["wR"].append(((s["x"] * s["vx"] + s["y"] * s["vy"]) / R + z[0]) / vesc)
            out["wT"].append(((-s["y"] * s["vx"] + s["x"] * s["vy"]) / R + z[1]) / vesc)
        self.s = {k: np.concatenate(v) for k, v in out.items()}
        return self.s


class Causes:
    """Expected counts for each cause on a grid of strengths; fit = multinomial per annulus."""

    def __init__(self, o, rng, nmock):
        C, F = o.mocks(nmock, rng)
        self.C, self.F = C.mean(0), F.mean(0)
        s = o.causes(rng)
        one = np.ones(len(s["R"]))
        self.s, self.h0 = s, hist(s["R"], s["wR"], s["wT"], one)
        self.grid = {"king": [((), self.C + self.F)], "energy": [], "reach": [], "stretch": []}
        for rc in np.geomspace(8, 600, 60):
            for nm, q in (("energy", "rE"), ("reach", "ra")):
                self.grid[nm].append(((rc,), self.make(s["wR"], s["wT"], 1 / (1 + (s[q] / rc) ** 4))))
        for a in np.arange(0.86, 1.061, 0.02):
            for b in np.arange(0.94, 1.141, 0.02):
                self.grid["stretch"].append(((a, b), self.make(s["wR"] * a, s["wT"] * b, one)))

    def make(self, x, y, w):
        """mock expectation x (3D sample with the cause / without); annulus totals kept"""
        c = self.C * hist(self.s["R"], x, y, w) / self.h0
        return c * self.C.sum((1, 2), keepdims=True) / c.sum((1, 2), keepdims=True) + self.F

    def fit(self, n):
        """Best strength of each cause for the counts n: {cause: lnL, par, chi2, expected counts}."""
        out = {}
        for nm, g in self.grid.items():
            L = [np.sum(n * np.log(e / e.sum((1, 2), keepdims=True))) for _, e in g]
            i = int(np.argmax(L))
            e = g[i][1] * n.sum((1, 2), keepdims=True) / g[i][1].sum((1, 2), keepdims=True)
            out[nm] = dict(
                lnL=float(L[i]), par=[float(x) for x in g[i][0]], chi2=float(np.sum((n - e) ** 2 / e)), exp=e
            )
        return out

    def at_total(self, nm):
        """the strength that gives the known number of stars above 0.8 v_esc"""
        s = self.s
        q = {"energy": "rE", "reach": "ra"}[nm]
        f = (np.hypot(s["wR"], s["wT"]) > 0.8) & (np.hypot(s["wR"], s["wT"]) < 1.5)
        inA = [(s["R"] >= a) & (s["R"] < b) for a, b in ANN]

        def ratio(rc):
            """Fraction of the stars above 0.8 v_esc that survive a cut at radius rc."""
            w = 1 / (1 + (s[q] / rc) ** 4)
            return sum(w[f & i].sum() / w[i].sum() * self.C[k].sum() for k, i in enumerate(inA)) / sum(
                f[i].sum() / i.sum() * self.C[k].sum() for k, i in enumerate(inA)
            )

        rcs = [p[0] for p, _ in self.grid[nm]]
        return int(np.argmin([abs(ratio(r) - KNOWN_FAST / 74) for r in rcs]))


def show(n, e):
    """Print observed / expected counts by annulus, direction and speed."""
    for i, (a, b) in enumerate(ANN):
        print(f"    {a}-{b}': speed bins {SPEED.tolist()}")
        for j, t in enumerate(("radial", "tangential")):
            print(f"      {t:10s} " + "  ".join(f"{x:6.1f}/{y:6.1f}" for x, y in zip(n[i, :, j], e[i, :, j])))


def outskirts_predict(c, rng, nsim=2000):
    """Before looking at the data: what would T_out and chi^2 be if each cause were the true one?

    Draws nsim Poisson realisations of each truth, fits all causes to each, prints and returns the
    percentiles.
    """
    out = {}
    truths = {
        "king": c.grid["king"][0],
        "energy": c.grid["energy"][c.at_total("energy")],
        "reach": c.grid["reach"][c.at_total("reach")],
        "stretch": ((0.94, 1.03), c.make(c.s["wR"] * 0.94, c.s["wT"] * 1.03, np.ones(len(c.s["R"])))),
    }
    for nm, (p, e) in truths.items():
        S = [c.fit(rng.poisson(e)) for _ in range(nsim)]
        T = np.array([x["reach"]["lnL"] - x["energy"]["lnL"] for x in S])
        X = {k: np.array([x[k]["lnL"] - x["king"]["lnL"] for x in S]) for k in ("energy", "reach", "stretch")}
        chi = np.array([x[nm]["chi2"] for x in S])
        out[nm] = dict(
            par=list(p),
            T=np.percentile(T, [2.5, 5, 50, 95, 97.5]).tolist(),
            chi2_95=float(np.percentile(chi, 95)),
            gain={k: np.percentile(v, [5, 50, 95]).tolist() for k, v in X.items()},
        )
        print(
            f"  truth {nm} {np.round(p,2).tolist()}: T_out 5/50/95% {np.percentile(T,[5,50,95]).round(1)}; gains over King (median) "
            + ", ".join(f"{k} {np.median(v):.1f}" for k, v in X.items())
            + f"; chi2 of the true cause, 95%: {np.percentile(chi,95):.1f} (24 bins)"
        )
        if nm != "king":
            show(e, c.grid["king"][0][1])
    return out


# ------------------------------------------------------------------------------------ core
class Core:
    """Central test: is the HST excess in six rings due to larger real dispersion or to larger errors?

    Holds the HST bright stars with their model densities. lam multiplies the intrinsic velocities of the
    model, s is the error scale (S_REF = reference).
    """
    def __init__(self, m, T, data, best):
        G = star_terms(T, data, best, True)["hst"]
        self.t, self.k = G[0]["T"], G[0]["k"]
        cat = lambda q: np.concatenate([g[q] for g in G])
        self.R, self.Rm, self.u, self.C, self.lf = (cat(q) for q in ("R", "Rm", "u", "C", "lf"))
        e = ring_edges("hst", self.R)
        self.ring = np.clip(np.searchsorted(e, self.R, side="right") - 1, 0, 5)
        self.err = np.sqrt(0.5 * (self.C[:, 0] + self.C[:, 2])) / S_REF
        lR = np.log(np.clip(self.Rm, self.t.R[0], self.t.R[-1]))
        self.sig2 = np.interp(lR, np.log(self.t.R), 0.5 * (self.t.mom["sR2"] + self.t.mom["sT2"])) / self.k**2
        self.rmed = np.array([np.median(self.R[self.ring == j]) for j in range(6)])
        self.s_equiv = np.array(
            [
                np.sqrt(
                    S_REF**2
                    + (KNOWN_LAM[j] ** 2 - 1)
                    * self.sig2[self.ring == j].mean()
                    / np.mean(self.err[self.ring == j] ** 2)
                )
                for j in range(6)
            ]
        )
        self.templates(m, best["r0"])

    def templates(self, m, r0):
        """Excess variance per unit dark mass at each star's radius, for a black hole (key 0) and for
        Plummer dark masses of scale SCALES [arcmin]; the stellar density is held fixed.
        """
        rho = density_from_mode2(m)
        Rg = np.geomspace(0.02, 3.0, 40) / r0
        v = lambda M: 0.5 * (M.project(Rg)["sig_pmR"] ** 2 + M.project(Rg)["sig_pmT"] ** 2)
        M0 = build_mode1(rho, m.r_t)
        v0 = v(M0)
        self.G = {}
        s0 = v0[0]
        for a in (0.0,) + SCALES:
            fr = 0.01 if a == 0 else 0.005
            mu = fr * M0.M_star
            if a == 0:
                cn = (
                    mu / s0 / build_mode1(rho, m.r_t, M_bh=mu, bh_mode="bw_2m").r_infl
                ) ** 1.75  # join at GM / sigma0^2
                M = build_mode1(rho, m.r_t, M_bh=mu, cusp_norm=cn, bh_mode="bw_2m")
            else:
                M = build_mode1(rho, m.r_t, rho_dm=plummer_halo(mu, a / r0))
            g = v(M) / v0 - 1
            self.G[a] = np.interp(np.log(self.R), np.log(Rg * r0), g) / fr  # per unit of M_dark / M_stars
            print(
                f"  template a={a:g}': excess variance per 1% dark mass at {np.round(self.rmed,2).tolist()}': "
                f"{np.round(0.01*np.interp(self.rmed, Rg*r0, g/fr),4).tolist()} (g_min/g_max {M.g_neg:.1e})"
            )

    def pc(self, u, lam, s, i):
        """Cluster probability density of the velocities u of stars i, with the model scaled by lam and the
        errors by s. Scaling velocities and errors by 1/lam lets one model table serve every lam.
        """
        f = (s / S_REF) ** 2 / lam**2
        q = dict(u=u[i] / lam[:, None], C=self.C[i] * f[:, None])
        return LK._pm_fast(self.t, self.Rm[i], q, 1.0, 0.0, self.k, False)[:, 0] / lam**2

    def lnl(self, u, lam, s, i, cell=None):
        """cluster fraction free in each ring."""
        p = self.pc(u, lam, s, i)
        c = self.ring[i] if cell is None else cell
        return LK._profile_eta(np.log(np.maximum(p, 1e-300)), self.lf[i], c, 6)[0]

    def rings(self, u):
        """(6,) best lam, best s, and their ln L."""
        L, S, a, b = np.zeros(6), np.zeros(6), np.zeros(6), np.zeros(6)
        for j in range(6):
            i = np.where(self.ring == j)[0]
            o = np.ones(len(i))
            r = minimize_scalar(
                lambda x: -self.lnl(u, np.exp(x) * o, S_REF * o, i),
                bounds=(-0.4, 0.6),
                method="bounded",
                options=dict(xatol=1e-3),
            )
            L[j], a[j] = np.exp(r.x), -r.fun
            r = minimize_scalar(
                lambda x: -self.lnl(u, o, x * o, i),
                bounds=(0.02, 6.0),
                method="bounded",
                options=dict(xatol=3e-3),
            )
            S[j], b[j] = r.x, -r.fun
        return L, S, a, b

    def split(self, u):
        """lam of the half with larger errors minus lam of the other half, R < 1.1 arcmin."""
        i = np.where(self.R < 1.1)[0]
        md = np.median(self.err[i])
        out = []
        for h in (i[self.err[i] > md], i[self.err[i] <= md]):
            o = np.ones(len(h))
            r = minimize_scalar(
                lambda x: -self.lnl(u, np.exp(x) * o, S_REF * o, h),
                bounds=(-0.4, 0.6),
                method="bounded",
                options=dict(xatol=1e-3),
            )
            out.append(np.exp(r.x))
        return out[0] - out[1]

    def dark(self, u):
        """{a: (lnL, level, M_dark/M_stars)}"""
        i = np.arange(len(self.R))
        s = np.full(len(i), S_REF)
        out = {}
        for a, g in self.G.items():
            f = lambda x: (
                1e10
                if x[1] < 0 or x[0] <= 0.3
                else -self.lnl(u, np.sqrt(x[0] * (1 + x[1] * g)), s, i) + 0.5 * ((x[0] - 1) / 0.05) ** 2
            )
            r = minimize(
                f,
                (1.0, 0.01),
                method="Nelder-Mead",
                options=dict(
                    xatol=1e-4, fatol=5e-3, initial_simplex=[(1.0, 0.004), (1.1, 0.004), (1.0, 0.02)]
                ),
            )
            out[a] = (-r.fun, r.x[0], r.x[1])
        return out

    def draw(self, rng, lam, s):
        """Simulated proper motions at the real star positions: model velocities times lam, plus errors
        drawn from each star's covariance at error scale s.
        """
        j, w, _ = LK._node_weights(self.Rm, self.t.R)
        node = np.where(rng.random(len(w)) < w, j + 1, j)
        v = np.zeros_like(self.u)
        t = self.t
        for nd in np.unique(node):
            i = np.where(node == nd)[0]
            c, h = t.centres(nd), 2 * t.V[nd] / t.n
            q = rng.choice(t.n**2, size=len(i), p=t.pm[nd].ravel() / t.pm[nd].sum())
            v[i] = (
                np.stack([c[q // t.n], c[q % t.n]], 1) + rng.normal(size=(len(i), 2)) * h / 12**0.5
            ) / self.k
        v *= lam[:, None]
        a, b, c = (self.C * ((s / S_REF) ** 2)[:, None]).T
        z = rng.normal(size=v.shape)
        return v + np.stack(
            [np.sqrt(a) * z[:, 0], b / np.sqrt(a) * z[:, 0] + np.sqrt(c - b * b / a) * z[:, 1]], 1
        )

    def s_ext(self, d):
        return max(d[a][0] for a in SCALES) - d[0.0][0]


def core_predict(c, rng, nmock):
    """Before looking at the data: distribution of the central test statistics under each explanation
    (larger errors, larger dispersion, and each dark-mass scale), from simulated catalogues.
    """
    one, sref = np.ones(len(c.R)), np.full(len(c.R), S_REF)
    print("ring radii", c.rmed.round(2), " error scale needed per ring", c.s_equiv.round(2))
    out = {}
    for nm, lam, s in (("errors", one, c.s_equiv[c.ring]), ("dispersion", KNOWN_LAM[c.ring], sref)):
        D, H = [], []
        for _ in range(nmock):
            u = c.draw(rng, lam, s)
            r = c.rings(u)
            D.append(r[2].sum() - r[3].sum())
            H.append(c.split(u))
        out[nm] = dict(D=D, split=H)
        print(
            f"  {nm:10s}: D_core {np.mean(D):6.2f} +- {np.std(D):.2f}, quantiles 2.5/5/95/97.5 {np.percentile(D,[2.5,5,95,97.5]).round(2)}; "
            f"lam(high err) - lam(low err) {np.mean(H):.3f} +- {np.std(H):.3f}",
            flush=True,
        )
    for a in c.G:  # amplitude set by the known ring excesses (level free)
        g = np.array([c.G[a][c.ring == j].mean() for j in range(6)])
        # ring errors ~ 2% in lam -> 4.4% in variance; level prior 5%
        q = minimize(
            lambda x: np.sum(((KNOWN_LAM**2 - x[0] * (1 + abs(x[1]) * g)) / 0.044) ** 2)
            + ((x[0] - 1) / 0.05) ** 2,
            (1.0, 0.02),
            method="Nelder-Mead",
            options=dict(xatol=1e-5, fatol=1e-5),
        ).x
        p, mu = (q[0],), abs(q[1])
        lam = np.sqrt(p[0] * (1 + mu * c.G[a]))
        S, M = [], []
        for _ in range(nmock // 2):
            d = c.dark(c.draw(rng, lam, sref))
            S.append(c.s_ext(d))
            M.append(d[0.0][2])
        out[f"dark{a:g}"] = dict(S=S, mu=mu, level=p[0])
        print(
            f"  truth a={a:g}' (M_dark/M_stars {mu:.4f}, level {p[0]:.3f}, ring lam {np.sqrt(p[0]*(1+mu*g)).round(3)}): "
            f"S_ext {np.mean(S):.2f} +- {np.std(S):.2f}, 5/50/95% {np.percentile(S,[5,50,95]).round(2)}",
            flush=True,
        )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("predict", "data"))
    ap.add_argument("--shape", default="4.5,2.25")
    ap.add_argument("--nmock", type=int, default=200)
    ap.add_argument("--part", default="both")
    a = ap.parse_args()
    m, T, data, best = setup([float(x) for x in a.shape.split(",")])
    rng = np.random.default_rng(4)
    js = os.path.join(ROOT, "data/interim", f"NGC6121_hypothesis_{a.shape.replace(',', '_')}_{a.stage}.json")
    res = {}
    if a.part in ("both", "outskirts"):
        o = Outskirts(m, T, data, best)
        cs = Causes(o, rng, a.nmock)
        if a.stage == "predict":
            res["outskirts"] = outskirts_predict(cs, rng)
        else:
            U = {k: data.sets[k]["u"] for k in o.keys}
            n = o.hist(U)
            f = cs.fit(n)
            print("T_out", round(f["reach"]["lnL"] - f["energy"]["lnL"], 2))
            for k, v in f.items():
                print(
                    f"  {k:8s} strength {np.round(v['par'],3).tolist()} gain over King {v['lnL']-f['king']['lnL']:.2f} chi2 {v['chi2']:.1f}"
                )
                show(n, v.pop("exp"))
            res["outskirts"] = dict(n=n.tolist(), fits=f)
    if a.part in ("both", "core"):
        c = Core(m, T, data, best)
        if a.stage == "predict":
            res["core"] = core_predict(c, rng, a.nmock)
        else:
            r = c.rings(c.u)
            d = c.dark(c.u)
            res["core"] = dict(
                lam=r[0].tolist(),
                s=r[1].tolist(),
                D=float(r[2].sum() - r[3].sum()),
                D_ring=(r[2] - r[3]).tolist(),
                split=float(c.split(c.u)),
                dark={str(k): v for k, v in d.items()},
                S_ext=float(c.s_ext(d)),
            )
            print(json.dumps(res["core"], indent=1))
    json.dump(res, open(js, "w"))
    print("wrote", js)
