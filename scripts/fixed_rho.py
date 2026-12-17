"""The brief's test on M4 (docs/BRIEF.md): take rho(r) from the star counts alone, then vary the Cuddeford-Louis
anisotropy at that rho(r), with or without a dark mass.

Stages
  density  Fit an Escaper density to the HST counts (F606W 14-19, R < 1.6', complete circles) and the Gaia counts
           (R > 2', NGC 6144 cut out). Velocities only weigh each Gaia star's membership, with one fixed velocity law.
           -> data/interim/NGC6121_fixed_rho.json
  few      A handful of models at that density: isotropic, radial, tangential, each with and without a dark mass,
           scored star by star and in blurred cells.  -> data/interim/NGC6121_fixed_rho_few.json

Notation used in all fixed_rho*.py scripts
  q    density parameters (W0, g, ln r0 [arcmin], ln q_unbound, ln eta) of gcdf.escapers.Escaper
  p    the same with the velocity scale and distance: (W0, g, ln r0, ln v0 [km/s], ln d [kpc], ln q_unbound, ln eta)
  d    star data (gcdf.likelihood.load_stars);  b, best: dictionary of scales and error parameters
  ff   model projected on the sky (CLForm or FreeForm);  mu: dark mass / stellar mass
  Radii R are in arcmin on the sky; models use units G = sigma = r0 = 1.

Usage: PYTHONPATH=. .venv/Scripts/python scripts/fixed_rho.py density | few
"""

import os, sys, json, time
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import chi2 as CHI2

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
from gcdf import likelihood as LK  # noqa: E402
from gcdf.escapers import _rho  # noqa: E402
from gcdf.darkcore import Base, DarkCore  # noqa: E402
from gcdf.flexcore import surface_excess  # noqa: E402
from gcdf.fastfix import fit_one, FastEscaper  # noqa: E402
from gcdf.freeform import FreeForm, Fit  # noqa: E402
from freeform_run import load  # noqa: E402
from escaper_run import set_field, set_mask, measure_h, apply_h, scales, model_at  # noqa: E402

# S_HST: HST error scale measured from stars in both catalogues; R_HST [arcmin]: limit of the HST counts;
# HE [arcmin]: edges of the HST rings
OUT = os.path.join(ROOT, "data/interim/NGC6121_fixed_rho.json")
S_HST, R_HST = 1.057, 1.6
HE = np.array([0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6])


def setup():
    """M4's data with the field model, the NGC 6144 cut and the measured field gradient.

    Returns (data, scales and error parameters, p of the older dark-mass fit, radii of the HST count stars [arcmin]).
    """
    esc = json.load(open(os.path.join(ROOT, "data/interim/NGC6121_escaper_real_uneven_mask.json")))
    _, d, best = load()
    d = set_mask(d)
    d = set_field(d, *esc["field"][:2])
    d = apply_h(d, *measure_h(d, verbose=False))
    p = np.array(json.load(open(os.path.join(ROOT, "data/interim/NGC6121_dark_real_fine_mask.json")))["p"])
    h = pd.read_csv(os.path.join(ROOT, "data/interim/NGC6121_hst.csv.gz"))
    return d, dict(best, s_hst=S_HST), p, h.R[(h.m606 > 14) & (h.m606 < 19) & (h.R < R_HST)].values


def surface(e, R):
    """projected density (model units) of all stars of an Escaper model at R [r0]"""
    x, w = np.polynomial.legendre.leggauss(80)
    rt = e.r_edge * 0.999999
    R = np.asarray(R, float)
    # line of sight z = R sinh t; density looked up as a function of the potential
    tm = np.arcsinh(np.sqrt(np.maximum(rt**2 - R**2, 0)) / R)
    u = np.concatenate([[1e-12], np.geomspace(1e-9, 1, 3000)]) * (e.W0 + e.E_cut) - e.E_cut
    tab = _rho(u, e.f, e.E_cut)
    t = 0.5 * (x + 1)[None] * tm[:, None]
    r = np.sqrt(R[:, None] ** 2 * (1 + np.sinh(t) ** 2))
    return (np.interp(-e.pot.phi(r), u, tab) * w[None] * tm[:, None] * R[:, None] * np.cosh(t)).sum(1)


class Counts:
    """Likelihood of the star counts for a trial density shape.

        d, best, p  as returned by setup();  Rh: radii of the HST count stars [arcmin]
    Attributes: pk = probability density of each Gaia star's velocity if it is a member, b = density under the field,
    R = Gaia radii, pos = survey limits and completeness, H = area integral of the field.
    """
    def __init__(self, d, best, p, Rh):
        # one fixed velocity law, from an earlier free-form fit, gives the membership weights pk
        F = Fit(FreeForm(DarkCore(Base(model_at(p)), [(0.02, 0.25 / np.exp(p[2]))])), d, scales(p, best))
        f = F.fit(3.0, 3.0)
        D = F.D["gaia"]
        s = F.ff.sig(d.sets["gaia"]["R"] / np.exp(p[2])) @ f["w"] / (F.ff.M2d * np.exp(2 * p[2]))
        self.pk = (D["A"] @ f["w"]) / np.maximum(s, 1e-300)
        self.b, self.R, self.pos, self.H, self.Rh = (
            D["b"],
            d.sets["gaia"]["R"],
            d.sets["gaia"]["pos"],
            D["H"],
            Rh,
        )
        self.x = np.geomspace(0.004, 61, 500)
        self.xi = np.geomspace(self.pos["Rmin"], self.pos["Rmax"], 600)

    def shape(self, q, base=None, model=None):
        """Surface density of the model q as a function of R [arcmin], normalised to 1 at the centre.

        base, model (optional, THEORY §23): the gcdf.flexcore.ShapedBase built on the same q and the DarkCore of the
        velocity model. The counts then see the same density as the velocities: the core correction m(r) and, with
        a black hole, its cusp. Without them this is the escaper model alone, as before.
        """
        e = FastEscaper(q[0], q[1], np.exp(q[3]), np.exp(q[4]))
        r0 = np.exp(q[2])
        s = surface(e, np.minimum(self.x / r0, e.r_edge * 0.99999))
        if base is not None or model is not None:
            s = s + surface_excess(base, self.x / r0, model)
        s[self.x / r0 >= e.r_edge] = 1e-300
        s = np.maximum(s / s[0], 1e-300)
        return lambda R: np.exp(np.interp(np.log(np.maximum(R, 0.004)), np.log(self.x), np.log(s)))

    def lnl(self, q, full=False, base=None, model=None):
        """ln L of the Gaia and HST counts for density q. Number of stars and field density are maximised over.

        full=True returns (Gaia ln L, HST ln L, normalisation of the cluster profile, field density, shape function).
        base, model: as in shape(), to include the core correction and the black-hole cusp.
        """
        s = self.shape(q, base, model)
        # G: expected Gaia stars per unit normalisation, with completeness
        G = np.trapezoid(
            2 * np.pi * self.xi**2 * LK._completeness_at(self.pos, self.xi) * s(self.xi), np.log(self.xi)
        )
        m = self.b.max()
        v, N, nf, _ = LK._profile_counts(s(self.R) * self.pk / m, self.b / m, G, self.H)
        # HST: ln L of the radii given their total number, p(R) ~ R s(R) inside R_HST
        y = np.geomspace(1e-3, R_HST, 800)
        lh = np.log(s(self.Rh)).sum() - len(self.Rh) * np.log(np.trapezoid(y * y * s(y), np.log(y)))
        return (v, lh, N, nf / 1.0, s) if full else v + lh

    def rings(self, q):
        """Counts in rings for a chi-square: Gaia array of (R, observed, expected), HST observed, HST expected."""
        _, _, N, nf, s = self.lnl(q, True)
        e = np.geomspace(self.pos["Rmin"], self.pos["Rmax"], 15)
        out = []
        for a, b in zip(e[:-1], e[1:]):
            r = np.geomspace(a, b, 60)
            c = 2 * np.pi * r * r * LK._completeness_at(self.pos, r)
            mod = np.trapezoid(c * (N * s(r) + nf * np.interp(r, *self.pos["hbar"])), np.log(r))
            n = np.sum((self.R >= a) & (self.R < b))
            out.append((np.sqrt(a * b), n, mod))
        y = np.geomspace(1e-3, R_HST, 4000)
        cu = np.r_[0, np.cumsum(0.5 * np.diff(y) * (s(y) * y)[1:] + 0.5 * np.diff(y) * (s(y) * y)[:-1])]
        pr = np.diff(np.interp(HE, y, cu))
        n = np.histogram(self.Rh, HE)[0]
        return np.array(out), n, n.sum() * pr / pr.sum()


def density():
    """Stage `density`: maximise the count likelihood from four starting points and compare with the old density."""
    t0 = time.time()
    d, best, p, Rh = setup()
    C = Counts(d, best, p, Rh)
    print(f"{len(Rh)} HST stars inside {R_HST}', {len(C.R)} Gaia stars; {time.time() - t0:.0f} s", flush=True)
    lo, hi = [1.5, 0.5, -1.5, -13, np.log(0.15)], [12, 3.2, 3, 0, 0]
    old = np.r_[p[:3], p[5:]]

    def fun(q):
        if np.any(q < lo) or np.any(q > hi):
            return 1e9
        try:
            return -C.lnl(q)
        except (ValueError, IndexError, FloatingPointError):
            return 1e9

    res = []
    # four starts: the old density and three quite different shapes
    for x0 in (
        old,
        [7, 1.2, np.log(0.9), -3, -1],
        [8, 0.8, np.log(0.8), -4, -0.8],
        [6, 1.8, np.log(1.0), -5, -0.6],
    ):
        r = minimize(
            fun,
            x0,
            method="Nelder-Mead",
            options=dict(
                maxiter=900,
                xatol=2e-3,
                fatol=0.02,
                initial_simplex=np.vstack(
                    [x0] + [np.array(x0) + np.eye(5)[i] * (0.4, 0.2, 0.15, 0.5, 0.15)[i] for i in range(5)]
                ),
            ),
        )
        res.append(r)
        print(
            f"  start {np.round(x0, 2)} -> {np.round(r.x, 3)} lnL {-r.fun:.2f} ({r.nfev} evals, {time.time() - t0:.0f} s)",
            flush=True,
        )
    q = min(res, key=lambda r: r.fun).x
    # report: half-density radius, critical radius, unbound fraction and chi-square of old and new
    for nm, z in (("old density", old), ("new density", q)):
        g, n, m = C.rings(z)
        a = ((g[:, 1] - g[:, 2]) ** 2 / g[:, 2]).sum()
        b = ((n - m) ** 2 / m).sum()
        e = model_at(np.r_[z[:3], 0, 0, z[3:]])
        s = C.shape(z)
        x = np.geomspace(0.01, 10, 4000)
        print(
            f"{nm}: lnL {C.lnl(z):.1f}; half-density radius {np.interp(-0.5, -s(x), x):.2f}', r_crit {e.r_crit * np.exp(z[2]):.1f}', unbound {100 * e.f_pe:.2f}%; chi2 Gaia {a:.1f}/14, HST {b:.1f}/7 (p {CHI2.sf(b, 7):.2g})\n   HST data/model {np.round(n / m, 2)}\n   Gaia data/model {np.round(g[:, 1] / g[:, 2], 3)}"
        )
    json.dump(dict(q=q.tolist(), old=old.tolist(), lnL=[-r.fun for r in res]), open(OUT, "w"))


def profile(ff, d, b, P, tol=0.02, rounds=12):
    """best v0 and distance (with its prior) of a model; s_hst and the other error scales fixed. Repeated quadratic fits to ln L on a small stencil in
    (ln v0 - ln d, ln d), keeping the best point ever evaluated. Returns (objective, Fit, solution, (ln v0, ln d), their sd); raises if not converged
    """
    sd = LK.d_prior_sd(P)
    cache = {}

    def ev(z):
        k = tuple(np.round(z, 7))
        if k not in cache:
            dd = float(np.exp(z[1]))
            F = Fit(ff, d, dict(b, v0=float(np.exp(z[0] + z[1])), d=dd))
            s = fit_one(F)
            cache[k] = (s["obj"] - 0.5 * ((dd - P["D"]) / sd) ** 2, F, s)
        return cache[k][0]

    c = np.array([np.log(b["v0"] / b["d"]), np.log(b["d"])])
    h = np.array([0.012, 0.015])
    for _ in range(rounds):
        # quadratic fit to ln L on 7 points around c (steps h), then a Newton step st to its maximum
        U = np.array([[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1], [1, 1], [-1, -1]], float)
        y = np.array([ev(c + u * h) for u in U])
        q = np.linalg.lstsq(
            np.c_[np.ones(7), U, U[:, 0] ** 2, U[:, 1] ** 2, U[:, 0] * U[:, 1]], y, rcond=None
        )[0]
        Q = -np.array([[2 * q[3], q[5]], [q[5], 2 * q[4]]])
        w, V = np.linalg.eigh(Q)
        st = V @ ((V.T @ q[1:3]) / np.maximum(w, 0.05))
        st *= min(1, 4 / max(np.abs(st).max(), 1e-12))
        new = c + st * h
        gain = ev(new) - y[0]
        # never move to a point worse than the best one already evaluated
        top = np.array(max(cache, key=lambda k: cache[k][0]))
        c = new if ev(new) >= ev(top) - 1e-9 else top
        if np.abs(st).max() < 0.5 and abs(gain) < tol + 0.05 * (np.abs(st).max() > 0.1) and w.min() > 0:
            # converged: covariance from the curvature, transformed to (ln v0, ln d)
            v, F, s = cache[tuple(np.round(c, 7))]
            C = np.linalg.inv(Q) * np.outer(h, h)
            J = np.array([[1, 1], [0, 1]])
            return v, F, s, J @ c, np.sqrt(np.diag(J @ C @ J.T))
    raise RuntimeError("v0, d not converged")


def keeps_rho(ff, ref, r0):
    """largest relative change of the surface density at 1-25' (a BH cusp may change it inside; beyond, the unbound stars thin out by 1-4%); a model above 0.02 is not at the fixed density"""
    R = np.geomspace(1.0, 25, 14) / r0
    return float(np.abs(ff.sig(R) / ref.sig(R) - 1).max())


def few():
    """Stage `few`: score seven anisotropies, each with no dark mass, a 1% black hole, and 2% in a 0.25 arcmin Plummer sphere."""
    from gcdf.clcore import CLForm, BoundBase
    from freeform_run import rings_TR
    import coarse_compare as CC

    t0 = time.time()
    d, best, p, _ = setup()
    P = d.params
    J = json.load(open(OUT))
    q = np.array(J["q"])
    rows = []
    ns, nd = CC.GRIDS[0]
    L = None
    cases = [("old density", "isotropic", (), np.inf, 0.0)] + [
        ("new density", nm + lab, parts, ra, al)
        for nm, ra, al in (
            ("isotropic", np.inf, 0.0),
            ("radial", 1.0, 0.25),
            ("radial", 1.0, 0.5),
            ("tangential", 1.0, -0.25),
            ("tangential", 1.0, -0.5),
            ("tangential", 2.0, -1.0),
            ("tangential", 3.0, -2.0),
        )
        for lab, parts in (("", ()), (" + 1% BH", ((0.01, 0.0),)), (" + 2% in 0.25'", ((0.02, 0.25),)))
    ]
    base = {}
    for dens, nm, parts, ra, al in cases:
        t1 = time.time()
        z = np.array(J["old"]) if dens.startswith("old") else q
        r0 = float(np.exp(z[2]))
        base.setdefault(dens, BoundBase(model_at(np.r_[z[:3], 0, 0, z[3:]])))
        rh = 4.645 / r0
        ff = CLForm(base[dens], [(m, a / r0) for m, a in parts], ra * rh, al)
        b = dict(best, r0=r0)
        val, F, f, y, se = profile(ff, d, b, P)
        # blurred comparison: simulate stars from the model and count them in cells
        v, _ = CC.simulate(F, f, np.random.default_rng(7))
        L = L or CC.layout(v, d, ns)
        n = CC.counts(
            {
                k: s["u"].reshape(len(s["R"]), -1) - (best["dv_los"] if k == "los" else 0)
                for k, s in d.sets.items()
            },
            d,
            L,
            nd,
        )
        c = CC.counts(v, d, L, nd)
        X = {k: CC.compare(n[k], c[k], CC.COPIES[k]) for k in n}
        # model / data rms proper motion in each HST ring
        sig = [
            float(np.sqrt((v["hst"][:, i] ** 2).mean() / (d.sets["hst"]["u"][i] ** 2).mean()))
            for i in [
                (d.sets["hst"]["R"] >= a_) & (d.sets["hst"]["R"] < b_)
                for a_, b_ in zip(L["hst"][0][:-1], L["hst"][0][1:])
            ]
        ]
        ref = CLForm(base[dens], (), np.inf, 0.0)
        dr = keeps_rho(ff, ref, r0)
        rows.append(
            dict(
                dens=dens,
                name=nm,
                parts=parts,
                ra=ra,
                alpha=al,
                lnL=val,
                v0=float(np.exp(y[0])),
                d=float(np.exp(y[1])),
                se=se.tolist(),
                g_neg=ff.g_neg,
                d_sigma=dr,
                chi2={k: [x[0], x[1]] for k, x in X.items()},
                TR=rings_TR(ff.table(np.ones(1)), F.best, d).tolist(),
                hst_model_over_data=sig,
            )
        )
        r = rows[-1]
        print(
            f"{dens} {nm:28s} ra {ra:g} rh al {al:+.2f}: lnL {val:.1f} v0 {r['v0']:.2f} d {r['d']:.3f} g_neg {ff.g_neg:.0e} dSigma {dr:.3f} | chi2 "
            + " ".join(f"{k} {x[0]:.0f}/{x[1]}" for k, x in X.items())
            + " | T/R "
            + " ".join(f"{x:.3f}" for x in r["TR"])
            + " | HST model/data "
            + " ".join(f"{x:.3f}" for x in sig)
            + f" | {time.time() - t1:.0f} s",
            flush=True,
        )
    json.dump(rows, open(OUT.replace(".json", "_few.json"), "w"))
    print(f"done {time.time() - t0:.0f} s")


if __name__ == "__main__":
    dict(density=density, few=few)[sys.argv[1] if len(sys.argv) > 1 else "density"]()
