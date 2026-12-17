"""Prepare the per-star arrays for the fast Jeans fit (scripts/jeans_fit.py) and save them once.

Building M4's data (membership field model, NGC 6144 mask, uneven background) takes ~2 min and drawing a fake cluster
from a distribution-function model another ~1 min. The Jeans fit needs only fixed per-star numbers, so they are
computed here once and stored in data/interim/jeans_<tag>.npz; every later fit loads them in well under a second.

Stored for each star (errors already scaled by the fixed error parameters of the M4 fit, as in gcdf.freeform.Fit):
    gaia   R [arcmin], u = (mu_R, mu_T) [mas/yr], covariance (cRR, cRT, cTT) [mas/yr]^2, field density b,
           and the completeness-weighted area element on a grid in R (for the star-count normalisation)
    hst    R, u, covariance, field density b, cell (for the cluster fraction of each radial cell)
    los    R, u [km/s], variance, field density b, outlier density po and fraction fo, cell
    counts radii of the HST stars used only for the star counts (R < R_HST)
    ref    the counts-only density of the escaper model rho(R) on a grid [arcmin]: the starting shape of the tracer
           density, which the Jeans fit then modulates freely
    D, eD  catalogue distance and its uncertainty [kpc]

Usage: PYTHONPATH=. .venv/Scripts/python -u scripts/jeans_prep.py real 0.0:20001 0.005:20002 0.01:20003
       ... dark:0.02:0.5:20201   (extended dark mass: 2% of the stars, Plummer scale 0.5 arcmin, no black hole)
"""

import os, sys, json, time, argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fixed_rho as X  # noqa: E402
import fixed_rho_mocks as M  # noqa: E402
from gcdf import likelihood as LK  # noqa: E402
from gcdf.freeform import Fit  # noqa: E402
from gcdf.escapers import _rho  # noqa: E402
from escaper_run import model_at  # noqa: E402

OUT = os.path.join(X.ROOT, "data/interim/jeans_{}.npz")


def reference_density(S):
    """Counts-only density of the escaper model (all stars, bound and escaping) on a grid of radius in arcmin."""
    q = S.q
    e = model_at(np.r_[q[:3], 0, 0, q[3:]])
    r = np.geomspace(1e-4, e.r_edge * 0.999, 400)  # model units (r0 = 1)
    u = np.concatenate([[1e-12], np.geomspace(1e-9, 1, 3000)]) * (e.W0 + e.E_cut) - e.E_cut
    rho = np.interp(-e.pot.phi(r), u, _rho(u, e.f, e.E_cut))
    return r * S.r0, rho


def arrays(d, best, Rh, model):
    """Per-star arrays of data d with the fixed error parameters best (model: any model, used only to build the Fit
    object from which the field densities are taken; they do not depend on the model)."""
    F = Fit(model, d, best)
    e = dict(LK.DEFAULT_ERR, **{q: v for q, v in best.items() if q in LK.ERR_KEYS})
    out = {}
    for key, s in d.sets.items():
        D = F.D[key]
        if s["kind"] == "pm":
            sc, fl = np.full(len(s["R"]), e[f"s_{key}"]), e[f"f_{key}"]
            if key == "gaia":
                sc = sc * (1 + e["c_gaia"] * np.exp(-s["R"] / e["R_gaia"]))
            C = s["C"] * sc[:, None] ** 2 + np.array([fl**2, 0, fl**2])
            out.update({f"{key}_R": s["R"], f"{key}_u": s["u"], f"{key}_C": C, f"{key}_b": D["b"]})
        else:
            s4 = e["s_los"] if e["s_los_g4"] is None else e["s_los_g4"]
            var = np.where(s["src"] == "G4", s4, e["s_los"]) ** 2 * s["C"] + e["f_los"] ** 2
            out.update(los_R=s["R"], los_u=s["u"] - e["dv_los"], los_var=var, los_b=D["b"], los_po=D["po"],
                       los_fo=np.array(D["fo"]), v_out=np.array(e["v_out_los"]))
        if key != "gaia":
            out[f"{key}_cell"] = s["cell"]
    # star-count normalisation: completeness x area element on a grid of ln R
    pos = d.sets["gaia"]["pos"]
    Rg = np.geomspace(pos["Rmin"], pos["Rmax"], 600)
    out.update(cnt_R=Rg, cnt_w=2 * np.pi * Rg * Rg * LK._completeness_at(pos, Rg), hst_count_R=Rh,
               R_HST=np.array(X.R_HST))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", nargs="+", help="'real' and/or fakes as bh:seed, e.g. 0.01:20003")
    a = ap.parse_args()
    t = time.time()
    S = M.Setup()  # built once for all requested data sets
    print(f"setup {time.time() - t:.0f} s", flush=True)
    r, rho = reference_density(S)
    for w in a.what:
        if w == "real":
            d, Rh, tag, truth = S.data, S.Rh, "real", {}
        elif w.startswith("dark"):
            # dark:<mu_d>:<a [arcmin]>:<seed>: extended dark component (Plummer) and no black hole
            _, md, ad, seed = w.split(":")
            md, ad, seed = float(md), float(ad), int(seed)
            d, Rh, sh = S.draw(0.0, seed, parts=((md, ad / S.r0),))
            tag, truth = f"dark_{md}_{ad}_{seed}", dict(bh=0.0, mu_d=md, a_d=ad, seed=seed, s_hst_true=sh, ra=M.RA,
                                                       alpha=M.AL)
        else:
            bh, seed = float(w.split(":")[0]), int(w.split(":")[1])
            d, Rh, sh = S.draw(bh, seed)
            tag, truth = f"fake_{bh}_{seed}", dict(bh=bh, seed=seed, s_hst_true=sh, ra=M.RA, alpha=M.AL)
        out = arrays(d, S.best, Rh, S.ref)
        out.update(ref_r=r, ref_rho=rho, D=np.array(S.P["D"]), eD=np.array(LK.d_prior_sd(S.P)),
                   truth=json.dumps(truth))
        np.savez_compressed(OUT.format(tag), **out)
        n = {k[:-2]: len(v) for k, v in out.items() if k.endswith("_R") and k not in ("cnt_R", "ref_r")}
        print(f"saved {OUT.format(tag)}  stars {n}  at {time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main()
