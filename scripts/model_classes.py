"""Classes of most likely models (THEORY §18.2): paired per-star comparison of fitted shapes.

Reads the per-star log-likelihood vectors written by scripts/fit_star.py --save-perstar (one
.npz per shape, in data/interim/perstar/<stem>/), from one or several fit runs (e.g. a King
grid and a multi-mass grid fitted with the same likelihood options and the same stars), and
reports for every shape its deficit to the best, the standard error (SE) of that deficit from
the per-star differences, and whether it belongs to the confidence class: 2 x deficit / SE below
the n-sigma threshold (2 sigma, one shape parameter: deficit < 1 SE). Also prints the parameter
ranges spanned by the class and where (dataset, radius) the best model wins. Between unrelated
families read z_vuong / undecided instead.

Only runs with the same set-up are comparable (stars, rfrac, positions, error-model options,
priors, mass split, table resolution). The set-up is stored with each fit and checked here;
single-mass runs need --split-mass to be compared with multimass ones. To compare models that
differ on purpose in an option (e.g. with and without the free centre), use --allow-different.

Usage:
  PYTHONPATH=. .venv/Scripts/python scripts/model_classes.py NGC6121_fitstar_king_v2 \
      NGC6121_fitstar_multimass_v2 [--sigma 2] [--n-shape 2] [--out data/interim/NGC6121_classes_v2.csv]
"""
import os
import sys
import json
import glob
import argparse
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_runs(stems, allow_different=False):
    """Per-star ln L of every model in the named runs; refuses runs fitted to different stars or with different settings."""
    vec, tot, shapes, parent, R, setup = {}, {}, {}, None, None, None
    for stem in stems:
        d = os.path.join(ROOT, "data", "interim", "perstar", stem)
        files = sorted(glob.glob(os.path.join(d, "*.npz")))
        if not files:
            raise FileNotFoundError(f"no per-star files in {d}")
        fam = stem.split("_fitstar_")[-1]
        for f in files:
            z = np.load(f, allow_pickle=False)
            lab = f"{fam}:{os.path.basename(f)[:-4]}"
            if parent is None:
                parent, R = z["parent"], z["R"]
            elif len(z["parent"]) != len(parent) or not np.array_equal(z["parent"], parent):
                raise ValueError(f"{lab}: different stars from the first run; not comparable")
            if "setup" not in z.files:
                raise ValueError(f"{lab}: fitted before 2026-12-13 (no stored set-up); refit it")
            su = json.loads(str(z["setup"]))
            setup = su if setup is None else setup
            diff = {k: (setup.get(k), su.get(k)) for k in set(setup) | set(su) if setup.get(k) != su.get(k)}
            if diff:
                msg = f"{lab}: different set-up from the first run (first, this): {diff}"
                if not allow_different or "split_mass" in diff or "selection" in diff:
                    raise ValueError(msg)
                print("WARNING " + msg)
            vec[lab] = z["ell"]
            tot[lab] = float(z["total"])
            shapes[lab] = dict(json.loads(str(z["par"])), run=fam)
    return vec, tot, pd.DataFrame.from_dict(shapes, orient="index"), parent, R


if __name__ == "__main__":
    from gcdf import confidence as CF
    ap = argparse.ArgumentParser()
    ap.add_argument("stems", nargs="+", help="per-star directory names (fit_star output stems)")
    ap.add_argument("--sigma", type=float, default=2.0, help="confidence level of the class, in sigma")
    ap.add_argument("--n-shape", type=int, default=None,
                    help="number of shape parameters (default: those that vary across the runs)")
    ap.add_argument("--allow-different", action="store_true", help="compare runs with different options")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    vec, tot, shapes, parent, R = load_runs(a.stems, a.allow_different)
    n_shape = a.n_shape or max(1, sum(shapes[c].nunique(dropna=False) > 1 for c in shapes if c != "run"))
    # groups for the breakdown: dataset x radial range
    rb = np.digitize(R, [1, 3, 10, 30])
    names = np.array(["<1'", "1-3'", "3-10'", "10-30'", ">30'"])
    by = np.char.add(np.char.add(parent.astype(str), ":"), names[rb])
    tab = CF.paired_compare(vec, tot, n_sigma=a.sigma, n_shape=n_shape, by=by)
    tab = tab.join(shapes, on="model")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 60)
    main = [c for c in tab.columns if not c.startswith("dlnL_")]
    print(tab[main].round(2).to_string(index=False))
    print(f"\nclass ({a.sigma:g} sigma, {n_shape} shape parameter(s): deficit < "
          f"{0.5 * CF.class_sigma(a.sigma, n_shape):.2f} SE): {int(tab.in_class.sum())} of {len(tab)} models")
    print(CF.class_ranges(tab, shapes).to_string())
    best, second = tab.model.iloc[0], (tab.model.iloc[1] if len(tab) > 1 else None)
    if second is not None:
        cols = [c for c in tab.columns if c.startswith("dlnL_")]
        print(f"\nwhere {best} beats {second} (positive = best wins), by dataset:radius:")
        print(tab.loc[1, cols].round(2).to_string())
    out = a.out or os.path.join(ROOT, "data", "interim", f"{a.stems[0].split('_fitstar_')[0]}_classes.csv")
    tab.to_csv(out, index=False)
    print(f"wrote {out}")
