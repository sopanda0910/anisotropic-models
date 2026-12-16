"""Blurred comparison of a model with the stars (PLAN.md 2026-12-16).

The model's velocities are blurred with the measured errors of each star. Model and data are then compared as star
counts in cells of radius x speed x direction, wide enough to hold many stars. This shows HOW a model fails, which a
total ln L does not. The HST error scale is fixed from the stars measured by both HST and Gaia, not from the
cluster's own motions.
Usage: PYTHONPATH=. .venv/Scripts/python scripts/coarse_compare.py [--mask]
       -> data/interim/NGC6121_coarse[_mask].json, figures/fitstar/NGC6121_coarse[_mask].png   (--mask: cut out NGC 6144)
"""

import os, sys, json, time
import numpy as np
import pandas as pd
from scipy.stats import chi2 as CHI2

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "scripts")]
from gcdf import likelihood as LK  # noqa: E402
from freeform_run import load  # noqa: E402
from escaper_run import set_field, set_mask, measure_h, apply_h, stage1, scales  # noqa: E402
import darkcore_run as DR  # noqa: E402

# number of rings per data set; copies of each real star in one simulation; number of simulations added up
NRING = dict(hst=6, gaia=8, los=6)
COPIES = dict(hst=300, gaia=40, los=300)
NB = 15  # copies per batch, batches


GRIDS = ((6, 3), (4, 1), (8, 1), (12, 4))  # speed cells, direction cells; the first is the main one


def crossmatch_scale():
    """(s_hst, sd, upper 95%) from HST - Gaia proper-motion differences; the Gaia scale and a 1 mas/yr outlier part are marginalised over"""
    x = pd.read_csv(os.path.join(ROOT, "data/interim/NGC6121_hst_gaia_xmatch.csv.gz"))
    x = x[x.h_pass_q.astype(bool) & x.pass_kin.astype(bool)]
    d = np.r_[x.dpmra - x.dpmra.median(), x.dpmdec - x.dpmdec.median()]
    g = np.r_[x.pmra_error, x.pmdec_error]
    t = np.r_[x.h_pmra_error, x.h_pmdec_error]
    # grids: HST error scale, Gaia error scale, outlier fraction
    sh, sg, fo = np.linspace(0.5, 1.8, 131), np.linspace(0.6, 3.5, 59), (0.003, 0.01, 0.02, 0.04, 0.08)
    L = np.array(
        [
            [
                [
                    np.sum(
                        np.log(
                            (1 - f) * np.exp(-(d**2) / 2 / v) / np.sqrt(v)
                            + f * np.exp(-(d**2) / 2 / (v + 1)) / np.sqrt(v + 1)
                        )
                    )
                    for f in fo
                ]
                for b in sg
                for v in [(a * t) ** 2 + (b * g) ** 2]
            ]
            for a in sh
        ]
    )
    p = np.exp(L - L.max()).sum((1, 2))
    p /= p.sum()
    m = p @ sh
    q = np.exp(L - L.max()).sum((0, 2))
    q /= q.sum()
    return (
        float(m),
        float(np.sqrt(p @ (sh - m) ** 2)),
        float(np.interp(0.95, np.cumsum(p), sh)),
        float(q @ sg),
        len(x),
    )


def simulate(F, f, rng):
    """{set: velocities (copies, stars, 1 or 2)} drawn from the fitted model at the position and with the errors of every real star"""
    ff, b, data = F.ff, F.best, F.data
    T = ff.table(f["w"])
    K = ff.K
    e = dict(LK.DEFAULT_ERR, **{q: v for q, v in b.items() if q in LK.ERR_KEYS})
    out, frac, p = {}, {}, K + 1
    # each real star takes its model velocity distribution from one of the two neighbouring radii
    for key, s in data.sets.items():
        m, N = COPIES[key], len(s["R"])
        j, w, _ = LK._node_weights(s["R"] / b["r0"], T.R)
        node = np.where(rng.random((m, N)) < w, j + 1, j)
        pm = s["kind"] == "pm"
        v = np.zeros((m, N, 2 if pm else 1))
        for nd in np.unique(node):
            i = np.where(node == nd)
            P = (T.pm if pm else T.los)[nd]
            c = np.cumsum(P.ravel())
            ed = T.edges(nd)
            dv = ed[1] - ed[0]
            q = np.minimum(np.searchsorted(c / c[-1], rng.random(len(i[0]))), P.size - 1)
            for a, u in enumerate(np.unravel_index(q, P.shape)):
                v[i[0], i[1], a] = ed[u] + dv * rng.random(len(q))
        if pm:
            v /= LK.K_PM * b["d"] / b["v0"]
            # covariance [[A, B], [B, C]] of the scaled measurement errors
            sc = np.full(N, e[f"s_{key}"])
            if key == "gaia":
                sc = sc * (1 + e["c_gaia"] * np.exp(-s["R"] / e["R_gaia"]))
            fl = e[f"f_{key}"]
            A, B, C = s["C"][:, 0] * sc**2 + fl**2, s["C"][:, 1] * sc**2, s["C"][:, 2] * sc**2 + fl**2
        else:
            v *= b["v0"]
            s4 = e["s_los"] if e["s_los_g4"] is None else e["s_los_g4"]
            A = np.where(s["src"] == "G4", s4, e["s_los"]) ** 2 * s["C"] + e["f_los"] ** 2
            bad = rng.random((m, N)) < e["f_out_los"]
            v[bad, 0] = e["v_out_los"] * rng.standard_normal(bad.sum())
        if key == "gaia":  # field stars: probability at each star's place, velocities from the field model
            fld = s["field"]
            h = fld["W"].sum(1)
            cl = (ff.sig(s["R"] / b["r0"]) @ f["w"]) / (ff.M2d * b["r0"] ** 2)
            pf = np.exp(f["x"][K]) * h
            pf = pf / (pf + cl)
            is_f = rng.random((m, N)) < pf
            i = np.where(is_f)
            W = np.cumsum(fld["W"] / h[:, None], 1)
            k = (rng.random(len(i[0]))[:, None] > W[i[1]]).sum(1).clip(0, W.shape[1] - 1)
            Lc = np.linalg.cholesky(fld["T"])
            xy = fld["m"][k] + np.einsum("nij,nj->ni", Lc[k], rng.standard_normal((len(k), 2)))
            th = s["theta"][i[1]]
            v[i[0], i[1], 0] = np.cos(th) * xy[:, 0] + np.sin(th) * xy[:, 1]
            v[i[0], i[1], 1] = -np.sin(th) * xy[:, 0] + np.cos(th) * xy[:, 1]
            frac[key] = float(pf.mean())
        else:
            eta = 1 / (1 + np.exp(-f["x"][p : p + s["n_cell"]]))
            p += s["n_cell"]
            pf = 1 - eta[s["cell"]]
            frac[key] = float(pf.mean())
            is_f = rng.random((m, N)) < pf
            v[is_f] = (s["vfield"] if not pm else 6.0) * rng.standard_normal(
                v[is_f].shape
            )  # HST field: far outside the cluster's motions
        if pm:
            # add the measurement errors (Cholesky factor of the covariance)
            z = rng.standard_normal((2, m, N))
            l = np.sqrt(A)
            v[..., 0] += l * z[0]
            v[..., 1] += B / l * z[0] + np.sqrt(C - (B / l) ** 2) * z[1]
        else:
            v[..., 0] += e["dv_los"] + np.sqrt(A) * rng.standard_normal((m, N))
            v[..., 0] -= e["dv_los"]
        out[key] = v
    return out, frac


def cells(u, R, rings, qs, nd):
    """index ring x speed x direction of velocities u (..., N, 1 or 2)"""
    r = np.broadcast_to(np.clip(np.searchsorted(rings, R, side="right") - 1, 0, len(rings) - 2), u.shape[:-1])
    sp = np.sqrt((u**2).sum(-1))
    ns = qs.shape[1] + 1
    k = (sp[..., None] > qs[r]).sum(-1)
    # direction: angle from radial (0) to tangential (nd - 1), folded into one quadrant
    d = (
        np.minimum((np.arctan2(np.abs(u[..., -1]), np.abs(u[..., 0])) / (np.pi / 2) * nd).astype(int), nd - 1)
        if u.shape[-1] == 2
        else 0
    )
    n1 = nd if u.shape[-1] == 2 else 1
    return np.bincount(((r * ns + k) * n1 + d).ravel(), minlength=(len(rings) - 1) * ns * n1).reshape(
        len(rings) - 1, ns, n1
    )


def layout(sim, data, ns):
    """rings with equal numbers of stars; speed cells equally filled by the model `sim`"""
    L = {}
    for k, s in data.sets.items():
        e = np.quantile(s["R"], np.linspace(0, 1, NRING[k] + 1))
        r = np.clip(np.searchsorted(e, s["R"], side="right") - 1, 0, NRING[k] - 1)
        sp = np.sqrt((sim[k] ** 2).sum(-1))
        L[k] = e, np.array(
            [np.quantile(sp[:, r == i], np.linspace(0, 1, ns + 1)[1:-1]) for i in range(NRING[k])]
        )
    return L


def counts(v, data, L, nd):
    """Star counts in the cells of layout L for every data set (nd: number of direction cells)."""
    return {k: cells(v[k], data.sets[k]["R"], *L[k], nd) for k in v}


def compare(n, sim, m):
    """chi2 of the counts n against the expected counts (m copies), per set; returns (chi2, dof, pulls, expected)"""
    # expected counts: the model fixes the fractions within a ring, the data the number in the ring
    ex = sim / sim.sum((1, 2), keepdims=True) * n.sum((1, 2), keepdims=True)
    pull = (n - ex) / np.sqrt(ex * (1 + 1 / m))
    return float((pull**2).sum()), n.size - len(n), pull, ex


if __name__ == "__main__":
    m = "_mask" if "--mask" in sys.argv else ""
    t0 = time.time()
    rng = np.random.default_rng(20261216)
    sh, sd, up, sg, nx = crossmatch_scale()
    print(
        f"HST error scale from {nx} stars in both catalogues: {sh:.3f} +- {sd:.3f}, upper 95% {up:.3f}; Gaia scale there {sg:.2f}",
        flush=True,
    )
    esc = json.load(open(os.path.join(ROOT, f"data/interim/NGC6121_escaper_real_uneven{m}.json")))
    _, data, best = load()
    P = data.params
    data = set_mask(data) if m else data
    data = set_field(data, *esc["field"][:2])
    h, hbar = measure_h(data, verbose=False)
    data = apply_h(data, h, hbar)
    p0 = json.load(open(os.path.join(ROOT, f"data/interim/NGC6121_dark_real_fine{m}.json")))["p"]
    out = dict(s_hst=[sh, sd, up], fits=[], coarse=[])
    keep = {}
    for tag, s in (("measured", sh), ("upper 95%", up)):
        DR.S_PRIOR = (s, 0.01)
        sc = DR.Scan(data, dict(scales(np.array(p0), best), s_hst=s), np.array(p0), P)
        res = []
        for a in (0.0, 0.25, 0.5, 1.0):
            near = None
            for mu in DR.MU_GRID:
                near = sc.run(((mu, a),), near=near)
                res.append(near)
                if near["lnL"] < max(r["lnL"] for r in res if r["parts"][0][1] == a) - 6:
                    break
        top = max(res, key=lambda r: r["lnL"])
        keep[tag] = sc, sc.null, top
        print(
            f"s_hst fixed {s:.2f}: gain per star-by-star fit {top['lnL'] - sc.null['lnL']:.1f} at {top['parts']}; v0 {np.exp(sc.null['y'][0]):.2f}->{np.exp(top['y'][0]):.2f} d {np.exp(sc.null['y'][1]):.3f}->{np.exp(top['y'][1]):.3f} ({time.time() - t0:.0f} s)",
            flush=True,
        )
        print(
            "     best at each size (arcmin):",
            {
                a: (
                    max((r for r in res if r["parts"][0][1] == a), key=lambda r: r["lnL"])["parts"][0][0],
                    round(max(r["lnL"] for r in res if r["parts"][0][1] == a) - sc.null["lnL"], 1),
                )
                for a in (0.0, 0.25, 0.5, 1.0)
            },
        )
        out["fits"].append(
            dict(
                tag=tag,
                s=s,
                gain=top["lnL"] - sc.null["lnL"],
                parts=top["parts"],
                grid=[[r["parts"], r["lnL"] - sc.null["lnL"]] for r in res],
            )
        )
    show = {}
    for tag, (sc, null, top) in keep.items():
        S, CT = {}, {}
        for nm, r in (("no mass", null), ("mass", top)):
            F, f = sc.state(r)
            S[nm], fr = simulate(F, f, rng)
            if nm == "no mass":
                Ls = {q: layout(S[nm], data, q[0]) for q in GRIDS}
            tot = {q: counts(S[nm], data, Ls[q], q[1]) for q in GRIDS}
            for _ in range(NB - 1):
                v = simulate(F, f, rng)[0]
                for q in GRIDS:
                    c = counts(v, data, Ls[q], q[1])
                    tot[q] = {k: tot[q][k] + c[k] for k in c}
            CT[nm] = tot
            print(
                tag,
                nm,
                "fraction of field stars",
                {k: round(v, 4) for k, v in fr.items()},
                "converged",
                f["ok"],
            )
            if nm == "no mass" and tag == "measured":  # self-test: data drawn from the model itself
                L = layout(S[nm], data, 6)
                c = counts(S[nm], data, L, 3)
                t = {k: [] for k in c}
                for q in range(30):
                    one = {k: v[q : q + 1] for k, v in S[nm].items()}
                    n1 = counts(one, data, L, 3)
                    for k in c:
                        t[k].append(compare(n1[k], c[k] - n1[k], COPIES[k] - 1)[0])
                print(
                    "self-test, chi2 / cells on data drawn from the model:",
                    {
                        k: f"{np.mean(v):.0f} +- {np.std(v) / 30**.5:.0f} / {c[k].size - len(c[k])}"
                        for k, v in t.items()
                    },
                    flush=True,
                )
        for ns, nd in GRIDS:
            L = Ls[(ns, nd)]
            n = counts(
                {
                    k: s["u"].reshape(len(s["R"]), -1) - (best["dv_los"] if k == "los" else 0)
                    for k, s in data.sets.items()
                },
                data,
                L,
                nd,
            )
            row = {}
            for k in n:
                a, b = (compare(n[k], CT[q_][(ns, nd)][k], COPIES[k] * NB) for q_ in ("no mass", "mass"))
                ring = (n[k] * np.log(b[3] / a[3])).sum((1, 2))
                row[k] = dict(
                    chi2=[a[0], b[0]],
                    dof=a[1],
                    p=[float(CHI2.sf(a[0], a[1])), float(CHI2.sf(b[0], b[1]))],
                    gain=float(ring.sum()),
                    gain_ring=ring.tolist(),
                    rings=L[k][0].tolist(),
                    chi2_ring=[(q[2] ** 2).sum((1, 2)).tolist() for q in (a, b)],
                )
                if (ns, nd) == (8, 1) and tag == "measured":
                    show[k] = L[k][0], a[2][..., 0], b[2][..., 0]
            out["coarse"].append(dict(tag=tag, ns=ns, nd=nd, sets=row))
            print(
                f"[{tag}] {ns} speeds x {nd} directions: "
                + " | ".join(
                    f"{k} chi2 {v['chi2'][0]:.0f} -> {v['chi2'][1]:.0f} / {v['dof']} (p {v['p'][0]:.3f} -> {v['p'][1]:.3f}) gain {v['gain']:.1f}"
                    for k, v in row.items()
                )
                + f" | total gain {sum(v['gain'] for v in row.values()):.1f}",
                flush=True,
            )
            if ns in (6, 8):
                print(
                    "     gain by ring:", {k: [round(q, 1) for q in v["gain_ring"]] for k, v in row.items()}
                )
                print(
                    "     chi2 by ring, no mass / mass:",
                    {k: [f"{x:.0f}/{y:.0f}" for x, y in zip(*v["chi2_ring"])] for k, v in row.items()},
                )
    json.dump(out, open(os.path.join(ROOT, f"data/interim/NGC6121_coarse{m}.json"), "w"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    cm = LinearSegmentedColormap.from_list("d", ["#1c5cab", "#86b6ef", "#f0efec", "#f0a08f", "#b3261e"])
    name = dict(hst="HST proper motions", gaia="Gaia proper motions", los="Line-of-sight velocities")
    fig, ax = plt.subplots(2, 3, figsize=(13, 7.6), constrained_layout=True)
    for j, k in enumerate(("hst", "gaia", "los")):
        e, a, b = show[k]
        for i, (q, lab) in enumerate(((a, "no dark mass"), (b, "with dark mass"))):
            im = ax[i, j].imshow(q, cmap=cm, vmin=-4, vmax=4, aspect="auto")
            ax[i, j].set_title(f"{name[k]}, {lab}", fontsize=10, loc="left")
            ax[i, j].set_yticks(
                range(len(q)), [f"{x:.2g}–{y:.2g}′" for x, y in zip(e[:-1], e[1:])], fontsize=8
            )
            ax[i, j].set_xticks([0, q.shape[1] - 1], ["slowest", "fastest"], fontsize=8)
            ax[i, j].set_xticks(np.arange(0.5, q.shape[1] - 1), minor=True)
            ax[i, j].set_yticks(np.arange(0.5, len(q) - 1), minor=True)
            ax[i, j].grid(which="minor", color="white", lw=2)
            ax[i, j].tick_params(which="both", length=0)
            for s in ax[i, j].spines.values():
                s.set_visible(False)
            for y, x in np.ndindex(q.shape):
                ax[i, j].text(
                    x,
                    y,
                    f"{q[y, x]:+.1f}",
                    ha="center",
                    va="center",
                    fontsize=7,
                    color="white" if abs(q[y, x]) > 3 else "#0b0b0b",
                )
    fig.colorbar(im, ax=ax, label="(observed − predicted stars) / expected noise", shrink=0.7)
    fig.suptitle("M4: star counts per cell of radius and speed against the blurred models", x=0.01, ha="left")
    fig.savefig(os.path.join(ROOT, f"figures/fitstar/NGC6121_coarse{m}.png"), dpi=130)
    print(f"done {time.time() - t0:.0f} s")
