"""Make a copy of a cached Jeans data set (scripts/jeans_prep.py) that keeps only the Gaia stars inside R_cut.

Purpose (THEORY §24.2): test whether a signal comes from the stars beyond R_cut, e.g. from the zone outside M4's
Jacobi radius at pericentre (~22'), where tidally heated and unbound stars are expected and a steady Jeans model
does not apply. The Gaia likelihood is a Poisson process over the footprint, so the footprint must end at R_cut too:
the star-count normalisation grid (cnt_R, cnt_w: completeness x area element on a grid of ln R) is truncated at R_cut,
with the end point interpolated so that the integral over ln R stops exactly there. LOS stars beyond R_cut are dropped
as well; HST data (all inside R_cut for M4) are unchanged.

Usage: PYTHONPATH=. .venv/Scripts/python scripts/jeans_cut.py <tag> <R_cut arcmin>
Writes data/interim/jeans_<tag>_r<R_cut>.npz.
"""

import sys

import numpy as np

tag, rc = sys.argv[1], float(sys.argv[2])
d = dict(np.load(f"data/interim/jeans_{tag}.npz"))
keep = d["gaia_R"] < rc
for k in ("gaia_R", "gaia_u", "gaia_C", "gaia_b"):
    d[k] = d[k][keep]
R, w = d["cnt_R"], d["cnt_w"]
inside = R < rc
w_end = np.interp(np.log(rc), np.log(R), w)
d["cnt_R"] = np.append(R[inside], rc)
d["cnt_w"] = np.append(w[inside], w_end)
# LOS stars beyond R_cut carry the same outer kinematics: drop them too (their cells simply lose members)
kl = d["los_R"] < rc
for k in ("los_R", "los_u", "los_var", "los_b", "los_po", "los_cell"):
    d[k] = d[k][kl]
print(f"LOS stars {kl.sum()} of {len(kl)} kept")
for k in ("hst_R", "hst_count_R"):
    if np.any(d[k] >= rc):
        print(f"warning: {k} has {np.sum(d[k] >= rc)} stars beyond R_cut (kept)")
out = f"data/interim/jeans_{tag}_r{rc:g}.npz"
np.savez_compressed(out, **d)
print(f"{out}: Gaia stars {keep.sum()} of {len(keep)} kept (R < {rc:g}')")
