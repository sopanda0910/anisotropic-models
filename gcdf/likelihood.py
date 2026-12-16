"""Per-star (discrete) likelihood for spherical, non-rotating models (THEORY §12.2).

Each star i at projected radius R_i with measured velocity u_i (Gaia PM (mu_R, mu_T), HST
relative PM (mu_R, mu_T), or LOS velocity) contributes

    L_i = eta_c(i) * p_cl(u_i | R_i) + (1 - eta_c(i)) * p_field(u_i),                (T.36)

    p_cl(u | R) = Integral P(v | R/r0) N(u - v/k; C_i') dv,   k = 4.7405 d / v0 (PM),
                                                               k = 1 / v0 (LOS, km/s),

where P(v | R) is the model's projected velocity distribution (gcdf.vdf), C_i' the star's
error covariance (scaled and floored, below), and p_field the field-star PM density, already
convolved with the star's errors (the `logLf` column written by the data pipeline). The
cluster fraction eta_c of each spatial cell is profiled out (maximised by EM) at every
evaluation, so membership is never fixed in advance and non-Gaussian velocity wings stay
with the cluster when the model predicts them.

The convolution is done cell by cell: each velocity cell of the table is treated as a
Gaussian blob of the same mass and variance (cell^2/12 per axis) at the cell centre, so that
the full error covariance, including the R-T correlation, is used:

    p_cl(u) = sum_cells M_cell N(u - c_cell/k; C_i' + (Delta/k)^2/12 I).

Error model per dataset: C_i' = s^2 C_i + f^2 I (s: error scale, f: floor, mas/yr or km/s).
Interpolation in R: linear in ln R between the two neighbouring table radii.
Stars outside the model (R > r_t) have p_cl = 0.

Parameters handled here (the "scales"): r0 [arcmin], v0 [km/s], d [kpc], error scales s_G,
s_H, s_L, floors, LOS systemic offset. Model-shape parameters (W0, anisotropy, ...) enter
through the VDF table, which is rebuilt by the caller.
"""
import os
import sys
import numpy as np
import pandas as pd

try:
    from . import fastlike as FL
    BACKEND = "fast"          # compiled kernels (gcdf/fastlike.py) and analytic gradients
except ImportError:
    FL, BACKEND = None, "numpy"
# BACKEND = "numpy" selects the reference implementation below (~250x slower, finite differences)


def limit_threads(procs):
    """Share the cores between `procs` parallel worker processes (call inside each worker)."""
    if FL is not None:
        FL.set_num_threads(max(1, min(FL.MAX_THREADS, (os.cpu_count() or 1) // max(1, procs))))


K_PM = 4.7405
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


# --------------------------------------------------------------------------- data
class StarData:
    """Per-star data of one cluster. Attributes per dataset name ('gaia', 'hst', 'los'):
    dict with R (arcmin), u (N,2) or (N,), C (N,3) = (cRR, cRT, cTT) or (N,) variance,
    logLf (field log-density, or None), cell (int, for eta), plus 'n_cell'."""

    def __init__(self, sets, params):
        self.sets, self.params = sets, params

    def summary(self):
        return {k: len(v["R"]) for k, v in self.sets.items()}


def load_stars(name, R_max_frac_rt=0.5, use=("gaia", "hst", "los"), hst_sample="bright",
               gaia_glim=19.0, los_vfield=40.0, dedup=True, positions=False, c_min=0.5, legacy=False):
    """Assemble per-star data from data/interim (formats: docs/DATA.md).

    Gaia: pass_kin stars (quality cuts), field density from the XD model (logLf), cells =
      the XD radial-bin x PA-sector cells.
    dedup: no star's proper motion is used twice. With positions=True a star in both
      catalogues keeps its GAIA entry and leaves the HST set: removing it from Gaia would
      punch a hole in the star counts that the completeness c(R) does not know about (audit
      2026-12-12: 23% of M4's stars at 2-2.5'). Without positions it keeps its HST entry, and
      only if that HST star really is in the HST sample used.
    HST: pass_q stars of the chosen sample ('bright', 'faint', 'all'); relative PMs; field
      density logLf from the pipeline; cells = 6 radial bins.
    LOS: Baumgardt 'mem' stars without binary flag; field = broad Gaussian (los_vfield km/s)
      around the systemic velocity; radial cells (_los_cells), the outermost holding ~1% of the
      stars, so that one star outside the model's edge cannot dominate the fit.
    legacy: the selection used before 2026-12-13 (HST-matched stars dropped from Gaia, one LOS
      cell, one c(R) for all magnitudes). Only for reproducing old numbers.
    R_max_frac_rt: only stars inside this fraction of the catalogue r_t.
    positions: also use the positions of the Gaia stars (star counts, T.37): Gaia stars
      are then restricted to R >= R_min,pos, the radius beyond which the fraction of G <
      gaia_glim sources passing the kinematic cuts stays >= c_min, and the cluster and
      field amounts are fitted with an extended (Poisson) likelihood instead of per-cell
      fractions.
    """
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    import gcdata
    p = gcdata.cluster_params(name)
    g = p["gaia_name"]
    I = os.path.join(ROOT, "data", "interim")
    Rmax = R_max_frac_rt * p["rt_arcmin"]
    sets = {}
    h = d = pairs = None
    if "hst" in use and os.path.exists(os.path.join(I, f"{g}_hst.csv.gz")):
        h = pd.read_csv(os.path.join(I, f"{g}_hst.csv.gz"))
        sel = h["pass_q"].astype(bool) & (h["R"] < Rmax)
        if hst_sample in ("bright", "faint"):
            sel &= h[hst_sample].astype(bool)
        h = h[sel & np.isfinite(h[["muR", "muT", "cRR", "cTT", "logLf"]]).all(1)]
        xm = os.path.join(I, f"{g}_hst_gaia_xmatch.csv.gz")
        if dedup and os.path.exists(xm):
            pairs = pd.read_csv(xm, usecols=["source_id", "h_id"])
    if "gaia" in use:
        d = pd.read_csv(os.path.join(I, f"{g}_gaia.csv.gz"))
        sel = d["pass_kin"].astype(bool) & (d["R"] < Rmax) & (d["phot_g_mean_mag"] < gaia_glim)
        if pairs is not None and legacy:
            sel &= ~d["source_id"].isin(pairs["source_id"])
        elif pairs is not None and not positions:
            sel &= ~d["source_id"].isin(pairs.loc[pairs["h_id"].isin(h["id"]), "source_id"])
        d = d[sel & np.isfinite(d[["muR", "muT", "cRR", "cTT", "logLf"]]).all(1)]
        pos = None
        if positions:
            src = _gaia_count_sources(name, gaia_glim)
            comp = _completeness_table(src["R"], src["passed"])
            ok = comp["c"] >= c_min
            # first bin from which all further bins (inside Rmax) pass
            inside = comp["R_hi"] <= Rmax * 1.0001
            bad = np.where(~ok & inside)[0]
            i0 = bad.max() + 1 if bad.size else 0
            Rmin_pos = float(comp["R_lo"][i0])
            d = d[d["R"] >= Rmin_pos]
            # The count integrals must stop where the Gaia download stops: area beyond the cone was
            # never searched (M4: cone 60', r_t = 100'; found 2026-12-13, see PLAN.md)
            R_out = float(Rmax) if legacy else float(min(Rmax, src["R"].max()))
            pos = dict(Rmin=Rmin_pos, Rmax=R_out, R_lo=comp["R_lo"].values,
                       R_hi=comp["R_hi"].values, c=comp["c"].values)
            if not legacy:
                pos["src"] = src        # lets split_by_component build c(R) per magnitude group
                if pairs is not None:
                    both = pairs.loc[pairs["source_id"].isin(d["source_id"]), "h_id"]
                    h = h[~h["id"].isin(both)]
    if h is not None:
        edges = np.quantile(h["R"], np.linspace(0, 1, 7))
        cell = np.clip(np.searchsorted(edges, h["R"].values) - 1, 0, 5)
        sets["hst"] = dict(R=h["R"].values, u=h[["muR", "muT"]].values,
                           C=h[["cRR", "cRT", "cTT"]].values, logLf=h["logLf"].values,
                           cell=cell, n_cell=6, kind="pm", mag=h["m606"].values,
                           xy=60.0 * h[["x", "y"]].values, uxy=h[["mux", "muy"]].values,
                           Cxy=h[["cxx", "cxy", "cyy"]].values)
    if d is not None:
        cells, inv = np.unique(d["cell"].values, return_inverse=True)
        th = np.arctan2(d["y"].values, d["x"].values)
        sets["gaia"] = dict(R=d["R"].values, u=d[["muR", "muT"]].values,
                            C=d[["cRR", "cRT", "cTT"]].values, logLf=d["logLf"].values,
                            cell=inv, n_cell=len(cells), kind="pm", mag=d["phot_g_mean_mag"].values,
                            theta=th, Cxy=d[["cxx", "cxy", "cyy"]].values,
                            xy=60.0 * d[["x", "y"]].values, uxy=d[["mux", "muy"]].values,
                            field=_gaia_field_model(os.path.join(I, f"{g}_gaia_xd.npz"),
                                                    d["cell"].values), pos=pos)
    if "los" in use and os.path.exists(os.path.join(I, f"{g}_los.csv.gz")):
        l = pd.read_csv(os.path.join(I, f"{g}_los.csv.gz"))
        sel = l["mem"].astype(bool) & ~l["bin_flag"].astype(bool) & (l["R"] < Rmax)
        l = l[sel & np.isfinite(l[["v_rel", "ev"]]).all(1)]
        lcell, n_lcell = (np.zeros(len(l), int), 1) if legacy else _los_cells(l["R"].values)
        sets["los"] = dict(R=l["R"].values, u=l["v_rel"].values, C=l["ev"].values ** 2,
                           logLf=None, vfield=los_vfield, cell=lcell, n_cell=n_lcell,
                           kind="los", mag=l["G"].values, xy=60.0 * l[["x", "y"]].values,
                           src=np.array(l["src"].astype(str).tolist()))
    return StarData(sets, p)


def _los_cells(R, q=(0.25, 0.5, 0.75, 0.9, 0.99), n_small=200):
    """Radial cells for the LOS cluster fraction. With one cell for all stars the fitted
    field fraction is ~0, so a single star beyond the model's edge costs ~ln N ~ 10 in lnL
    (M4: one star at 57.8' acted as a hard lower limit on r_t). In a small outer cell it costs
    ~ln(N_cell). Small samples (< n_small) keep one cell."""
    if len(R) < n_small:
        return np.zeros(len(R), int), 1
    return np.searchsorted(np.quantile(R, q), R), len(q) + 1


def _group_mag_ranges(mag, comp):
    """Magnitude interval (lo, hi) of each component's stars, with the boundaries half-way
    between neighbouring groups and open outer ends. The groups must not overlap."""
    js = sorted(np.unique(comp), key=lambda j: mag[comp == j].min())
    lo, out = -np.inf, {}
    for a, b in zip(js, list(js[1:]) + [None]):
        hi = np.inf
        if b is not None:
            m_a, m_b = mag[comp == a].max(), mag[comp == b].min()
            if m_a > m_b + 1e-6:
                raise ValueError("mass groups overlap in magnitude: no completeness per group")
            hi = 0.5 * (m_a + m_b)
        out[int(a)] = (lo, hi)
        lo = hi
    return out


def split_by_component(data, comp):
    """Multi-mass bookkeeping (THEORY §14.4): split each dataset by the model component of
    each star. comp: {set name: int array, one component index per star}. Returns StarData
    with sets '<name>@<j>', each carrying 'parent' (the original set name, which selects the
    error model), 'comp' (j) and 'idx' (the stars' positions in the parent set, so per-star
    results can be reassembled in the original order). The positional (star-count) term is
    then evaluated per group, i.e. conditional on the stars' magnitude group, and with that
    group's own completeness c(R | magnitude). Faint stars are lost more often in the crowded
    core (M4 at 2-3': 51% of the faintest group pass the cuts, 68% of the brightest), so one
    c(R) for all groups would imitate mass segregation. R_min,pos is common to all groups."""
    sets = {}
    for key, s in data.sets.items():
        c = np.asarray(comp[key], int)
        N = len(s["R"])
        pos = s.get("pos")
        src = pos.get("src") if pos else None
        ranges = _group_mag_ranges(s["mag"], c) if src is not None else None
        for j in np.unique(c):
            sel = np.where(c == j)[0]
            s2 = {}
            for kk, vv in s.items():
                if isinstance(vv, np.ndarray) and vv.shape[:1] == (N,):
                    s2[kk] = vv[sel]
                else:
                    s2[kk] = vv
            if "field" in s:
                s2["field"] = dict(s["field"], W=s["field"]["W"][sel])
            if ranges is not None:
                lo, hi = ranges[int(j)]
                mm = (src["G"] >= lo) & (src["G"] < hi)
                t = _completeness_table(src["R"][mm], src["passed"][mm], n_min=100)
                s2["pos"] = dict(Rmin=pos["Rmin"], Rmax=pos["Rmax"], R_lo=t["R_lo"].values,
                                 R_hi=t["R_hi"].values, c=t["c"].values)
            s2.update(parent=s.get("parent", key), comp=int(j), idx=sel)
            sets[f"{key}@{int(j)}"] = s2
    return StarData(sets, data.params)


def set_parents(data):
    return {s.get("parent", k) for k, s in data.sets.items()}


def _gaia_count_sources(name, glim=19.0, refresh=False):
    """R [arcmin], G and pass_astrom of every Gaia source with a PM and G < glim in the
    downloaded cone: the raw material of c(R) and c(R | magnitude). Cached as
    data/interim/<name>_gaia_count_sources_G<glim>.npz."""
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    import gcdata
    import prepare_gaia as PG
    p = gcdata.cluster_params(name)
    out = os.path.join(ROOT, "data", "interim", f"{p['gaia_name']}_gaia_count_sources_G{glim:g}.npz")
    if os.path.exists(out) and not refresh:
        with np.load(out) as z:
            return {k: z[k] for k in ("R", "G", "passed")}
    raw = PG.load(p)
    raw = raw[raw["phot_g_mean_mag"] < glim].copy()
    PG.quality_cuts(raw, glim, 3.0, 0.02, p)
    ra0, de0 = np.radians(p["ra0"]), np.radians(p["dec0"])
    ra, de = np.radians(raw["ra"].values), np.radians(raw["dec"].values)
    cosd = np.sin(de0) * np.sin(de) + np.cos(de0) * np.cos(de) * np.cos(ra - ra0)
    src = dict(R=np.degrees(np.arccos(np.clip(cosd, -1, 1))) * 60.0,
               G=raw["phot_g_mean_mag"].values.astype(float),
               passed=raw["pass_astrom"].values.astype(bool))
    np.savez_compressed(out, **src)
    return src


def _completeness_table(R, passed, nbin=40, n_min=0):
    """c(R) = fraction passed in log-spaced radial bins. n_min > 0: neighbouring bins are
    merged until each holds at least n_min sources (n_min = 100: c good to ~5%)."""
    edges = np.geomspace(max(R[R > 0].min(), 0.05), R.max(), nbin + 1)
    n_all = np.histogram(R, edges)[0]
    if n_min > 0:
        keep, acc = [0], 0
        for i, k in enumerate(n_all):
            acc += k
            if acc >= n_min:
                keep.append(i + 1)
                acc = 0
        if len(keep) == 1:
            keep.append(nbin)
        keep[-1] = nbin                      # leftover sources join the last bin
        edges = edges[keep]
        n_all = np.histogram(R, edges)[0]
    n_ok = np.histogram(R[passed], edges)[0]
    c = np.where(n_all > 0, n_ok / np.maximum(n_all, 1), 0.0)
    return pd.DataFrame(dict(R_lo=edges[:-1], R_hi=edges[1:], n_all=n_all, n_pass=n_ok, c=c))


def gaia_completeness(name, glim=19.0, nbin=40, refresh=False):
    """Astrometric completeness c(R): the fraction of all Gaia sources with a PM and
    G < glim in the downloaded cone that pass the astrometric quality cuts 1-7 of
    scripts/prepare_gaia.py (pass_astrom), in log-spaced radial bins. The parallax cut
    (cut 9) is NOT part of c: it removes foreground field stars, not members, and only
    rescales the (free) field density. This is the average over magnitude; mass groups use
    c(R | magnitude), see split_by_component.
    Assumes members and field stars at the same R pass the quality cuts equally often (both
    are limited by crowding). Sources with no 5/6-parameter solution at all are not in the
    cone either, so c overestimates completeness where detection itself fails (the core);
    the positional term is therefore used only where c is high."""
    src = _gaia_count_sources(name, glim, refresh)
    return _completeness_table(src["R"], src["passed"], nbin)


def sigma_shape(T, R_arcmin, r0):
    """Projected number-density shape s(R) [arcmin^-2] of the model, normalised so that
    Integral s 2 pi R dR = 1 over the whole cluster; 0 beyond the last table radius."""
    if not hasattr(T, "_M2d"):
        x = np.geomspace(T.R[0], T.R[-1], 2000)
        Sx = np.exp(np.interp(np.log(x), np.log(T.R), np.log(np.maximum(T.Sigma, 1e-300))))
        T._M2d = np.trapezoid(2 * np.pi * x * x * Sx, np.log(x)) + np.pi * T.R[0] ** 2 * T.Sigma[0]
    Rm = np.asarray(R_arcmin, float) / r0
    S = np.exp(np.interp(np.log(np.maximum(Rm, 1e-300)), np.log(T.R), np.log(np.maximum(T.Sigma, 1e-300))))
    S = np.where(Rm <= T.R[-1], S, 0.0)
    return S / (T._M2d * r0 * r0)


def _completeness_at(pos, R):
    """Completeness of the star counts at R [arcmin], interpolated in ln R, times the fraction of the circle that is not masked."""
    Rc = np.sqrt(pos["R_lo"] * pos["R_hi"])
    c = np.interp(np.log(R), np.log(Rc), pos["c"])
    return c * np.interp(R, *pos["open"]) if "open" in pos else c      # open: fraction of each circle not cut out (escaper_run.set_mask)


def _count_integrals(T, r0, pos, n=600):
    """(G, H): completeness-weighted integrals over area of the cluster profile and of a uniform field, the Poisson normalisation."""
    R = np.geomspace(pos["Rmin"], pos["Rmax"], n)
    c = _completeness_at(pos, R)
    w = 2 * np.pi * R * R          # dA = 2 pi R dR = 2 pi R^2 dlnR
    G = np.trapezoid(w * c * sigma_shape(T, R, r0), np.log(R))
    H = np.trapezoid(w * c, np.log(R))
    return G, H


def _profile_counts(a, b, G, H, n_iter=60):
    """Maximise sum ln(N a_i + n b_i) - N G - n H over N, n >= 0 (extended likelihood;
    a_i = s(R_i) p_cl,i, b_i = p_f,i). Concave: damped 2D Newton. Returns (value, N, n, q)."""
    N = 0.5 * len(a) / max(G, 1e-300)
    nf = 0.5 * len(a) / max(H, 1e-300)
    for _ in range(n_iter):
        L = N * a + nf * b + 1e-300
        g = np.array([np.sum(a / L) - G, np.sum(b / L) - H])
        haa, hab, hbb = -np.sum(a * a / L**2), -np.sum(a * b / L**2), -np.sum(b * b / L**2)
        Hm = np.array([[haa, hab], [hab, hbb]])
        try:
            step = -np.linalg.solve(Hm, g)
        except np.linalg.LinAlgError:
            step = g * 1e-3
        x0 = np.array([N, nf])
        t = 1.0
        f0 = np.sum(np.log(L)) - N * G - nf * H
        while t > 1e-8:
            x1 = np.maximum(x0 + t * step, 1e-12)
            f1 = np.sum(np.log(x1[0] * a + x1[1] * b + 1e-300)) - x1[0] * G - x1[1] * H
            if f1 >= f0 - 1e-12:
                break
            t *= 0.5
        N, nf = x1
        if np.max(np.abs(x1 - x0) / np.maximum(x0, 1e-9)) < 1e-12:
            break
    L = N * a + nf * b + 1e-300
    val = float(np.sum(np.log(L)) - N * G - nf * H)
    return val, N, nf, N * a / L


def _gaia_field_model(path, xd_cell, min_mean=0.5, min_sigma=0.5):
    """Field PM model for each Gaia star from the membership XD fit (docs/DATA.md §4): the
    field Gaussians (mean m_k, covariance T_k, in the (mu_x, mu_y) frame) with the star's
    cell weights. Components that sit on the cluster (|m_k| < min_mean mas/yr AND both
    dispersions < min_sigma mas/yr) are dropped: such a component absorbs the cluster's own
    non-Gaussian wings (seen in NGC 288: m = (-0.02, -0.02), sigma = (0.13, 0.19))."""
    z = np.load(path)
    m, T, w = z["m"][1:], z["T"][1:], z["w"][:, 1:]
    keep = [k for k in range(len(m))
            if not (np.hypot(*m[k]) < min_mean and np.sqrt(T[k].diagonal()).max() < min_sigma)]
    dropped = [k for k in range(len(m)) if k not in keep]
    W = w[xd_cell][:, keep]
    W = W / np.clip(W.sum(1, keepdims=True), 1e-300, None)
    return dict(m=m[keep], T=T[keep], W=W, dropped=dropped)


def field_logpdf_gaia(s, err_scale, floor):
    """log field density at each Gaia star's PM, convolved with its (scaled) errors.
    PMs are rotated back from (mu_R, mu_T) to (mu_x, mu_y)."""
    f = s["field"]
    c, sn = np.cos(s["theta"]), np.sin(s["theta"])
    ux = c * s["u"][:, 0] - sn * s["u"][:, 1]
    uy = sn * s["u"][:, 0] + c * s["u"][:, 1]
    a = s["Cxy"][:, 0] * err_scale**2 + floor**2
    b = s["Cxy"][:, 1] * err_scale**2
    cc = s["Cxy"][:, 2] * err_scale**2 + floor**2
    lk = np.stack([_logN2(ux - f["m"][k, 0], uy - f["m"][k, 1], a + f["T"][k, 0, 0],
                          b + f["T"][k, 0, 1], cc + f["T"][k, 1, 1]) for k in range(len(f["m"]))], 1)
    lk = lk + np.log(np.clip(f["W"], 1e-300, None))
    mx = lk.max(1)
    return mx + np.log(np.exp(lk - mx[:, None]).sum(1))


# --------------------------------------------------------------------------- model side
def _node_weights(Rm, Rtab):
    """Indices j and weights w for linear interpolation in ln R between table nodes."""
    lR, lT = np.log(np.maximum(Rm, 1e-300)), np.log(Rtab)
    j = np.clip(np.searchsorted(lT, lR) - 1, 0, len(Rtab) - 2)
    w = np.clip((lR - lT[j]) / (lT[j + 1] - lT[j]), 0.0, 1.0)
    inside = Rm <= Rtab[-1]
    return j, w, inside


def _logN2(dx, dy, a, b, c):
    """ln of a 2D Gaussian with covariance [[a, b], [b, c]] at offset (dx, dy)."""
    det = a * c - b * b
    q = (c * dx * dx - 2 * b * dx * dy + a * dy * dy) / det
    return -0.5 * q - np.log(2 * np.pi) - 0.5 * np.log(det)


def p_cluster_pm(T, R_model, u, C, k, chunk=2000):
    """p_cl(u | R) for PM stars. u (N,2) mas/yr, C (N,3) (cRR, cRT, cTT) incl. scale/floor,
    k = 4.7405 d / v0 (model velocity per mas/yr). Returns density in (mas/yr)^-2."""
    N = len(R_model)
    out = np.zeros(N)
    j, w, inside = _node_weights(R_model, T.R)
    for node in np.unique(np.concatenate([j, j + 1])):
        for side, wt in ((0, 1 - w), (1, w)):
            idx = np.where(inside & ((j + side) == node) & (wt > 0))[0]
            if idx.size == 0:
                continue
            c = T.centres(node) / k                   # cell centres in mas/yr
            M = T.pm[node]                             # (n, n)
            keep = M > 1e-12 * M.max()
            cR, cT = np.meshgrid(c, c, indexing="ij")
            cR, cT, Mk = cR[keep], cT[keep], M[keep]
            add = (2 * T.V[node] / T.n / k) ** 2 / 12.0
            for s in range(0, idx.size, chunk):
                ii = idx[s:s + chunk]
                a = C[ii, 0][:, None] + add
                b = C[ii, 1][:, None]
                cc = C[ii, 2][:, None] + add
                lp = _logN2(u[ii, 0][:, None] - cR[None], u[ii, 1][:, None] - cT[None], a, b, cc)
                out[ii] += wt[ii] * (np.exp(lp) * Mk[None]).sum(1)
    return out


def p_cluster_los(T, R_model, u, var, k):
    """p_cl(u | R) for LOS stars: u (N,) km/s, var (N,) km^2/s^2, k = 1/v0."""
    N = len(R_model)
    out = np.zeros(N)
    j, w, inside = _node_weights(R_model, T.R)
    for node in np.unique(np.concatenate([j, j + 1])):
        for side, wt in ((0, 1 - w), (1, w)):
            idx = np.where(inside & ((j + side) == node) & (wt > 0))[0]
            if idx.size == 0:
                continue
            c = T.centres(node) / k
            M = T.los[node]
            add = (2 * T.V[node] / T.n / k) ** 2 / 12.0
            s2 = var[idx][:, None] + add
            d = u[idx][:, None] - c[None]
            out[idx] += wt[idx] * (np.exp(-0.5 * d * d / s2) / np.sqrt(2 * np.pi * s2) * M[None]).sum(1)
    return out


def _profile_eta(lc, lf, cell, n_cell, n_iter=40):
    """Maximise sum ln(eta_c e^lc + (1-eta_c) e^lf) over eta per cell. The function is
    concave in eta, so a safeguarded Newton iteration converges to machine precision in a
    few steps (precision matters: the result is differentiated numerically by the optimiser).
    Returns (total log-likelihood, eta per cell, per-star membership probability)."""
    m = np.maximum(lc, lf)
    pc, pf = np.exp(lc - m), np.exp(lf - m)
    dlt = pc - pf
    eta = np.full(n_cell, 0.9)
    lo, hi = 1e-9, 1 - 1e-12
    for _ in range(n_iter):
        e = eta[cell]
        den = e * pc + (1 - e) * pf + 1e-300
        g = np.bincount(cell, weights=dlt / den, minlength=n_cell)
        h = -np.bincount(cell, weights=(dlt / den) ** 2, minlength=n_cell)
        step = np.where(h < 0, -g / np.minimum(h, -1e-300), 0.0)
        new = np.clip(eta + step, lo, hi)
        # if the maximum is on the boundary, Newton keeps pushing into it: clip handles it
        if np.max(np.abs(new - eta)) < 1e-13:
            eta = new
            break
        eta = new
    e = eta[cell]
    den = e * pc + (1 - e) * pf + 1e-300
    tot = np.log(den) + m
    q = e * pc / den
    return float(tot.sum()), eta, q


# --------------------------------------------------------------------------- likelihood
DEFAULT_ERR = dict(s_gaia=1.0, f_gaia=0.01, s_hst=1.0, f_hst=0.0, s_los=1.0, f_los=0.0, dv_los=0.0,
                   s_los_g4=None, f_out_los=0.0, v_out_los=300.0, c_gaia=0.0, R_gaia=4.0)
# Options added 2026-12-12 after the M4 residual diagnosis (PLAN.md 2026-12-10); all off by default:
#   s_los_g4   separate LOS error scale for Gaia RVS ('G4') velocities (None: same as s_los)
#   f_out_los  fraction of a broad outlier term in the LOS cluster density: Gaussian of
#              dispersion v_out_los [km/s] (convolved with the errors). Absorbs gross RV
#              outliers that the 40 km/s field term cannot.
#   c_gaia     Gaia error scale rising towards the crowded core:
#              s(R) = s_gaia (1 + c_gaia exp(-R / R_gaia)), R in arcmin
# A prior on s_hst is set through fit_scales(priors={"s_hst": (1.1, 0.15)}): the M4 HST-Gaia
# cross-match gives s_HST = 1.08 overall and 0.95-1.28 by radius, with s_Gaia free.
ERR_KEYS = ("s_gaia", "s_hst", "s_los", "dv_los", "s_los_g4", "f_out_los", "c_gaia")
LOG_KEYS = {"r0", "v0", "d", "s_gaia", "s_hst", "s_los", "s_los_g4", "f_out_los", "c_gaia"}
START_EXTRA = dict(s_los_g4=1.0, f_out_los=0.01, c_gaia=0.5)


# Central-difference steps of the optimiser, in optimisation coordinates (log parameters:
# relative steps). lnL has small kinks in r0, where stars cross the radial nodes of the table;
# scipy's default steps (~1e-6) follow single kinks and the line search then stalls.
FD_STEP_LOG = 1e-3
FD_STEP = dict(dv_los=0.01, dx=0.05, dy=0.05)
# Bounds, as factors of the starting value (r0, v0, d) or absolute (the rest). They only stop
# runaway fits (two M4 King shapes went to r0 ~ 1e84-1e148).
BOUND_FACTOR = dict(r0=50.0, v0=10.0, d=3.0)
BOUNDS = dict(s_gaia=(0.05, 50.0), s_hst=(0.05, 50.0), s_los=(0.05, 50.0), s_los_g4=(0.05, 200.0),
              f_out_los=(1e-7, 0.5), c_gaia=(1e-4, 50.0))
# Starting points, as factors on the nominal start. The M4 King grid showed two families of
# optima: (low v0, s_hst ~ 2) and (high v0, s_hst ~ 0.45).
MULTISTART = ({}, dict(r0=0.75, v0=1.12, s_hst=0.6), dict(r0=1.3, v0=0.92, s_hst=1.7))


def d_prior_sd(P):
    """Standard deviation of the catalogue distance prior [kpc], floored at 2%."""
    return max(P["eD"], 0.02 * P["D"])


def _err_tag(key, s):
    """Which error model a PM set uses: 'gaia' or 'hst' (by its parent set name)."""
    return "gaia" if s.get("parent", key) == "gaia" else "hst"


def _table(T, key):
    """T is one VDF table, or a dict {set name: table} (multi-mass: one per component)."""
    return T[key] if isinstance(T, dict) else T


def recentre(data, dx, dy):
    """Star data seen from a shifted cluster centre (dx, dy) [arcsec, x = east, y = north]
    relative to the catalogue centre: R, the (mu_R, mu_T) components and their covariances
    are recomputed from the stored sky positions and Cartesian PMs. The selection of stars
    (and of the radial cells used for the field fractions) is kept as defined about the
    catalogue centre; for offsets of a few arcsec that is a negligible approximation for the
    count integrals of the positional term, whose inner edge is ~1 arcmin or more."""
    if dx == 0 and dy == 0:
        return data
    sets = {}
    for key, s in data.sets.items():
        s2 = dict(s)
        x = s["xy"][:, 0] - dx / 60.0
        y = s["xy"][:, 1] - dy / 60.0
        s2["R"] = np.hypot(x, y)
        if s["kind"] == "pm" and "uxy" in s:
            th = np.arctan2(y, x)
            c, sn = np.cos(th), np.sin(th)
            ux, uy = s["uxy"][:, 0], s["uxy"][:, 1]
            s2["u"] = np.stack([ux * c + uy * sn, -ux * sn + uy * c], 1)
            cxx, cxy, cyy = s["Cxy"][:, 0], s["Cxy"][:, 1], s["Cxy"][:, 2]
            s2["C"] = np.stack([cxx * c * c + 2 * cxy * sn * c + cyy * sn * sn,
                                (cyy - cxx) * sn * c + cxy * (c * c - sn * sn),
                                cxx * sn * sn - 2 * cxy * sn * c + cyy * c * c], 1)
            if "theta" in s:
                s2["theta"] = th
        sets[key] = s2
    return StarData(sets, data.params)


def loglike(T, data, r0, v0, d, err=None, d_prior=True, per_set=False, return_q=False, per_star=None):
    """Total log-likelihood of the star data for a model table T and scales.
    err: dict overriding DEFAULT_ERR. d_prior: Gaussian prior on d from the catalogue.
    per_star: optional dict, filled with each set's per-star log-likelihood terms (for the
    positional set: ln[N s(R_i) p_cl,i + n p_f,i]; the global -N G - n H term is stored
    under '<set>_global'). Used to locate where in R a model gains or loses.
    T: one VDF table, or a dict {set name: table} for multi-mass data (split_by_component).
    Error-model options (s_los_g4, f_out_los, c_gaia): see DEFAULT_ERR."""
    e = dict(DEFAULT_ERR, **(err or {}))
    out, qs = {}, {}
    for key, s in data.sets.items():
        Tk = _table(T, key)
        Rm = s["R"] / r0
        if s["kind"] == "pm":
            tag = _err_tag(key, s)
            sc, fl = e[f"s_{tag}"], e[f"f_{tag}"]
            if tag == "gaia" and e["c_gaia"]:
                sc = sc * (1.0 + e["c_gaia"] * np.exp(-s["R"] / e["R_gaia"]))
            k = K_PM * d / v0
            if BACKEND == "fast":
                pc = _pm_fast(Tk, Rm, s, sc, fl, k, False)[:, 0]
                lf = _field_fast(s, sc, fl)[:, 0] if "field" in s else s["logLf"]
            else:
                sc2 = np.reshape(np.asarray(sc, float) ** 2, (-1, 1))
                C = s["C"] * sc2 + np.array([fl**2, 0, fl**2])[None]
                pc = p_cluster_pm(Tk, Rm, s["u"], C, k)
                lf = field_logpdf_gaia(s, sc, fl) if "field" in s else s["logLf"]
        else:
            sc = e["s_los"]
            if e["s_los_g4"] is not None and "src" in s:
                sc = np.where(s["src"] == "G4", e["s_los_g4"], e["s_los"])
            var = sc ** 2 * s["C"] + e["f_los"] ** 2
            u = s["u"] - e["dv_los"]
            if BACKEND == "fast":
                pc = FL.los_kernel(Tk.los, Tk.V, np.log(Tk.R), 1.0 / v0, np.log(np.maximum(Rm, 1e-300)), u,
                                   np.asarray(sc ** 2 * s["C"], float), e["f_los"] ** 2)[:, 0]
            else:
                pc = p_cluster_los(Tk, Rm, u, var, 1.0 / v0)
            fo = min(max(float(e["f_out_los"]), 0.0), 0.5)
            if fo > 0:
                so2 = e["v_out_los"] ** 2 + var
                pc = (1 - fo) * pc + fo * np.exp(-0.5 * u * u / so2) / np.sqrt(2 * np.pi * so2)
            sf2 = s["vfield"] ** 2 + var
            lf = -0.5 * u * u / sf2 - 0.5 * np.log(2 * np.pi * sf2)
        if s.get("pos") is not None:
            G, H = _count_integrals(Tk, r0, s["pos"])
            m_ = np.max(lf)
            a = sigma_shape(Tk, s["R"], r0) * pc * np.exp(-m_)
            b = np.exp(lf - m_)
            tot, Ncl, nf, q = _profile_counts(a, b, G, H)
            tot += len(a) * m_
            out[key] = tot
            qs[key] = q
            qs[key + "_counts"] = (float(Ncl), float(nf))   # expected numbers (the e^-m_ scaling cancels)
            if per_star is not None:
                per_star[key] = np.log(Ncl * a + nf * b + 1e-300) + m_
                per_star[key + "_global"] = float(-Ncl * G - nf * H)
            continue
        lc = np.log(np.maximum(pc, 1e-300))
        tot, eta, q = _profile_eta(lc, lf, s["cell"], s["n_cell"])
        out[key] = tot
        qs[key] = q
        if per_star is not None:
            ee = eta[s["cell"]]
            mx = np.maximum(lc, lf)
            per_star[key] = mx + np.log(ee * np.exp(lc - mx) + (1 - ee) * np.exp(lf - mx) + 1e-300)
    lp = 0.0
    if d_prior:
        P = data.params
        lp = -0.5 * ((d - P["D"]) / d_prior_sd(P)) ** 2
    total = sum(out.values()) + lp
    if return_q:
        return total, out, qs
    return (total, out) if per_set else total


def _pm_fast(T, Rm, s, sc, fl, k, deriv):
    """Proper-motion likelihood of each star: model table convolved with the star's errors (sc: error scale, fl: error floor)."""
    sc2 = np.broadcast_to(np.asarray(sc, float) ** 2, Rm.shape).copy()
    return FL.pm_kernel(T.pm, T.V, np.log(T.R), k, np.log(np.maximum(Rm, 1e-300)), s["u"], s["C"],
                        sc2, fl**2, FL.NSIG, deriv)


def _field_fast(s, sc, fl):
    """ln probability density of each proper motion under the Gaussian-mixture field, rotated from (R, T) to (x, y)."""
    f = s["field"]
    c, sn = np.cos(s["theta"]), np.sin(s["theta"])
    ux = c * s["u"][:, 0] - sn * s["u"][:, 1]
    uy = sn * s["u"][:, 0] + c * s["u"][:, 1]
    sc2 = np.broadcast_to(np.asarray(sc, float) ** 2, ux.shape).copy()
    return FL.field_kernel(ux, uy, s["Cxy"], sc2, fl**2, f["m"], f["T"], np.log(np.clip(f["W"], 1e-300, None)))


def _dln_sigma(T, Rm):
    """d ln sigma_shape / d ln r0: minus the local slope of ln Sigma(ln R), minus 2."""
    lT, lS = np.log(T.R), np.log(np.maximum(T.Sigma, 1e-300))
    lR = np.log(np.maximum(Rm, 1e-300))
    j = np.clip(np.searchsorted(lT, lR) - 1, 0, len(lT) - 2)
    slope = np.where((lR > lT[0]) & (lR < lT[-1]), (np.diff(lS) / np.diff(lT))[j], 0.0)
    return -slope - 2.0


def loglike_grad(T, data, r0, v0, d, err=None, d_prior=True):
    """loglike and its analytic gradient: (total, {name: derivative}), the derivative being with
    respect to ln(parameter) for LOG_KEYS and to the parameter itself for dv_los. One call costs
    about as much as loglike. The cluster fractions and star counts are maximised inside, so by
    the envelope theorem only the explicit dependence on the parameters contributes. dx, dy are
    not included (fit_scales uses finite differences for them). Needs BACKEND = "fast"."""
    e = dict(DEFAULT_ERR, **(err or {}))
    tot_all, gr = 0.0, {}

    def add(name, x):
        gr[name] = gr.get(name, 0.0) + float(x)

    for key, s in data.sets.items():
        Tk = _table(T, key)
        Rm = s["R"] / r0
        dpc, dlf = {}, {}                       # per-star derivatives of p_cl and ln p_field
        if s["kind"] == "pm":
            tag = _err_tag(key, s)
            sc, fl = e[f"s_{tag}"], e[f"f_{tag}"]
            dc = 0.0
            if tag == "gaia" and e["c_gaia"]:
                w = e["c_gaia"] * np.exp(-s["R"] / e["R_gaia"])
                sc, dc = sc * (1.0 + w), w / (1.0 + w)
            K = _pm_fast(Tk, Rm, s, sc, fl, K_PM * d / v0, True)
            pc = K[:, 0]
            dpc = {"r0": K[:, 1], "v0": -K[:, 2], "d": K[:, 2], f"s_{tag}": K[:, 3]}
            if "field" in s:
                F = _field_fast(s, sc, fl)
                lf, dlf = F[:, 0], {f"s_{tag}": F[:, 1]}
            else:
                lf = s["logLf"]
            if tag == "gaia" and e["c_gaia"]:
                dpc["c_gaia"] = dpc["s_gaia"] * dc
                if dlf:
                    dlf["c_gaia"] = dlf["s_gaia"] * dc
        else:
            g4 = (s["src"] == "G4") if (e["s_los_g4"] is not None and "src" in s) else np.zeros(len(Rm), bool)
            vs = np.where(g4, e["s_los_g4"] if e["s_los_g4"] is not None else 1.0, e["s_los"]) ** 2 * s["C"]
            var = vs + e["f_los"] ** 2
            u = s["u"] - e["dv_los"]
            K = FL.los_kernel(Tk.los, Tk.V, np.log(Tk.R), 1.0 / v0, np.log(np.maximum(Rm, 1e-300)), u, vs,
                              e["f_los"] ** 2)
            fo = min(max(float(e["f_out_los"]), 0.0), 0.5)
            so2 = e["v_out_los"] ** 2 + var
            po = np.exp(-0.5 * u * u / so2) / np.sqrt(2 * np.pi * so2) if fo > 0 else np.zeros(len(u))
            pc = (1 - fo) * K[:, 0] + fo * po
            ds = (1 - fo) * K[:, 3] + fo * po * vs * (u * u / so2**2 - 1 / so2)
            sf2 = s["vfield"] ** 2 + var
            lf = -0.5 * u * u / sf2 - 0.5 * np.log(2 * np.pi * sf2)
            dsf = vs * (u * u / sf2**2 - 1 / sf2)
            dpc = {"r0": (1 - fo) * K[:, 1], "v0": -(1 - fo) * K[:, 2], "s_los": np.where(g4, 0, ds),
                   "s_los_g4": np.where(g4, ds, 0), "dv_los": (1 - fo) * K[:, 4] + fo * po * u / so2,
                   "f_out_los": fo * (po - K[:, 0])}
            dlf = {"s_los": np.where(g4, 0, dsf), "s_los_g4": np.where(g4, dsf, 0), "dv_los": u / sf2}
        if s.get("pos") is not None:
            G, H = _count_integrals(Tk, r0, s["pos"])
            m_ = np.max(lf)
            a = sigma_shape(Tk, s["R"], r0) * pc * np.exp(-m_)
            tot, Ncl, _, q = _profile_counts(a, np.exp(lf - m_), G, H)
            tot += len(a) * m_
            R = np.geomspace(s["pos"]["Rmin"], s["pos"]["Rmax"], 600)     # dG/dln r0
            dG = np.trapezoid(2 * np.pi * R * R * _completeness_at(s["pos"], R) * sigma_shape(Tk, R, r0)
                              * _dln_sigma(Tk, R / r0), np.log(R))
            # _profile_counts works with b = p_field e^-m: N is unaffected by the scaling
            add("r0", np.sum(q * _dln_sigma(Tk, Rm)) - Ncl * dG)
        else:
            tot, _, q = _profile_eta(np.log(np.maximum(pc, 1e-300)), lf, s["cell"], s["n_cell"])
        tot_all += tot
        qp = np.where(pc > 1e-300, q / np.maximum(pc, 1e-300), 0.0)
        for kk, v in dpc.items():
            add(kk, np.sum(qp * v))
        for kk, v in dlf.items():
            add(kk, np.sum((1 - q) * v))
    if d_prior:
        P = data.params
        tot_all += -0.5 * ((d - P["D"]) / d_prior_sd(P)) ** 2
        add("d", -(d - P["D"]) * d / d_prior_sd(P) ** 2)
    return tot_all, gr


class ParamSpace:
    """The fitted scale/nuisance parameters and their optimisation coordinates (log for
    positive quantities, LOG_KEYS). Shared by fit_scales and gcdf.confidence so that
    covariances refer to exactly the coordinates that were optimised."""

    def __init__(self, data, free, fixed=None, x0=None):
        P = data.params
        par_sets = set_parents(data)
        self.keys = [k for k in free if not (k.endswith("hst") and "hst" not in par_sets)
                     and not ("los" in k and "los" not in par_sets)]
        self.fixed = dict(fixed or {})
        self.start = dict(r0=P["rc_arcmin"], v0=P["sig0"], d=P["D"], s_gaia=1.0, s_hst=1.0,
                          s_los=1.0, dv_los=0.0, dx=0.0, dy=0.0)
        for k, v in START_EXTRA.items():
            if k in self.keys:
                self.start[k] = v
        if x0:
            self.start.update(x0)
        self.centre_free = bool(("dx" in self.keys) or ("dy" in self.keys)
                                or self.fixed.get("dx", 0) or self.fixed.get("dy", 0))

    def unpack(self, x):
        """Vector of free parameters -> dictionary of all parameters (LOG_KEYS are fitted as logarithms)."""
        par = dict(self.start, **self.fixed)
        for k, v in zip(self.keys, x):
            par[k] = np.exp(v) if k in LOG_KEYS else v
        return par

    def pack(self, par):
        return np.array([np.log(par[k]) if k in LOG_KEYS else par[k] for k in self.keys], float)

    @staticmethod
    def err(par):
        return {k: par[k] for k in ERR_KEYS if k in par}

    def data_for(self, data, par):
        return recentre(data, par["dx"], par["dy"]) if self.centre_free else data


def log_prior(par, priors):
    """Gaussian priors {name: (mean, sd)} on fitted parameters (e.g. s_hst: (1.1, 0.15))."""
    return float(sum(-0.5 * ((par[k] - m) / s) ** 2 for k, (m, s) in (priors or {}).items() if k in par))


def fit_scales(T, data, x0=None, free=("r0", "v0", "d", "s_gaia", "s_hst", "s_los", "dv_los"),
               fixed=None, d_prior=True, maxiter=600, polish=False, priors=None, starts=({},),
               info=None):
    """Maximise loglike over the scale/nuisance parameters for a fixed model table.
    Add "dx", "dy" to `free` to fit the cluster centre (arcsec offsets from the catalogue
    centre, see recentre). Optional extra parameters (see DEFAULT_ERR): "s_los_g4",
    "f_out_los", "c_gaia" in `free` or `fixed`. priors: {name: (mean, sd)} Gaussian priors,
    e.g. {"s_hst": (1.1, 0.15)}. Returns (best dict, max log posterior, per-set loglike; the
    prior term, if any, is included in the total and reported as parts['prior']).
    starts: starting points as factors on the nominal start (MULTISTART for real fits). Each
    gets a short optimisation (analytic gradients, loglike_grad); the two best distinct ones are then run to convergence.
    info: optional dict, filled with start_lnL (after the short runs), final_lnL and spread
    (lnL difference between the two converged runs: > ~1 means the surface is multimodal or a
    run stalled, and the fit should be looked at)."""
    from scipy.optimize import minimize
    ps = ParamSpace(data, free, fixed, x0)
    unpack, centre_free = ps.unpack, ps.centre_free

    def nll(x):
        par = unpack(x)
        dat = ps.data_for(data, par)
        return -(loglike(T, dat, par["r0"], par["v0"], par["d"], ps.err(par), d_prior=d_prior)
                 + log_prior(par, priors))

    h = np.array([FD_STEP_LOG if k in LOG_KEYS else FD_STEP.get(k, 1e-3) for k in ps.keys])

    def fun(x):
        """(-log posterior, gradient): analytic, except dx, dy (and everything without numba)."""
        par = unpack(x)
        out = np.zeros(len(x))
        todo = range(len(x))
        if BACKEND == "fast":
            f, g = loglike_grad(T, ps.data_for(data, par), par["r0"], par["v0"], par["d"], ps.err(par), d_prior)
            f = -(f + log_prior(par, priors))
            for j, k in enumerate(ps.keys):
                gp = 0.0
                if priors and k in priors:
                    gp = -(par[k] - priors[k][0]) / priors[k][1] ** 2 * (par[k] if k in LOG_KEYS else 1.0)
                out[j] = -(g.get(k, 0.0) + gp)
            todo = [j for j, k in enumerate(ps.keys) if k in ("dx", "dy")]
        else:
            f = nll(x)
        for j in todo:
            e = np.zeros(len(x)); e[j] = h[j]
            out[j] = (nll(x + e) - nll(x - e)) / (2 * h[j])
        return f, out

    bounds = []
    for k in ps.keys:
        if k in BOUND_FACTOR:
            c, w = np.log(ps.start[k]), np.log(BOUND_FACTOR[k])
            bounds.append((c - w, c + w))
        elif k in BOUNDS:
            bounds.append(tuple(np.log(BOUNDS[k])))
        else:
            bounds.append((None, None))

    def lbfgs(x, nit):
        r = minimize(fun, x, method="L-BFGS-B", jac=True, bounds=bounds,
                     options=dict(maxiter=nit, ftol=1e-13, gtol=1e-5))
        return r.x, float(r.fun)

    def converge(x, f):
        """L-BFGS-B restarted from its own result until it stops improving; then r0 is stepped
        by 2% and 5% each way to escape a kink where the line search stalled."""
        for _ in range(4):
            for _ in range(4):
                x1, f1 = lbfgs(x, maxiter)
                gain = f - f1
                if gain > 0:
                    x, f = x1, f1
                if gain < 0.01:
                    break
            if "r0" not in ps.keys:
                break
            j, moved = ps.keys.index("r0"), False
            x_try, f_try = x, f
            for step in (-0.05, -0.02, 0.02, 0.05):
                x1 = x.copy(); x1[j] += step
                f1 = nll(x1)
                if f1 < f_try - 0.01:
                    x_try, f_try, moved = x1, f1, True
            if not moved:
                break
            x, f = x_try, f_try
        return x, f

    short = []
    for fac in starts:
        p0 = dict(ps.start)
        for k, v in fac.items():
            if k in ps.keys:
                p0[k] = p0[k] * v
        x0_ = ps.pack(p0)
        short.append(lbfgs(x0_, 12) if len(starts) > 1 else (x0_, np.inf))
    short.sort(key=lambda t: t[1])
    runs = [converge(*short[0])]
    for x1, f1 in short[1:]:
        if np.max(np.abs(x1 - short[0][0])) > 0.01:      # a distinct second candidate
            runs.append(converge(x1, f1))
            break
    x, f_best = min(runs, key=lambda t: t[1])
    if info is not None:
        fr = [-f for _, f in runs]
        info.update(start_lnL=[-f for _, f in short], final_lnL=fr, spread=max(fr) - min(fr))
    if polish:
        res2 = minimize(nll, x, method="Nelder-Mead",
                        options=dict(maxiter=200 * len(x), xatol=1e-5, fatol=1e-4, adaptive=True))
        if res2.fun < f_best:
            x = res2.x
    best = unpack(x)
    dat = ps.data_for(data, best)
    tot, parts = loglike(T, dat, best["r0"], best["v0"], best["d"], ps.err(best), d_prior=d_prior, per_set=True)
    if priors:
        parts = dict(parts, prior=log_prior(best, priors))
        tot += parts["prior"]
    if not centre_free:
        best.pop("dx"); best.pop("dy")
    return best, tot, parts


# --------------------------------------------------------------------------- mocks
def mock_like(T, data, r0, v0, d, err=None, seed=1, frac_field=0.0):
    """Mock catalogue with the same stars (positions, errors, field densities) as `data`, but
    velocities drawn from the model table T with scales (r0, v0, d) and the error model
    `err`. A fraction frac_field of stars keep their real velocities (as a crude field).
    Stars beyond the model's outermost table radius (~ r_t) cannot be members of the mock
    cluster and are removed."""
    import copy
    rng = np.random.default_rng(seed)
    e = dict(DEFAULT_ERR, **(err or {}))
    out = copy.deepcopy(data)
    for key, s in out.sets.items():
        ok = s["R"] / r0 < T.R[-1]
        for kk, vv in list(s.items()):
            if isinstance(vv, np.ndarray) and vv.shape[:1] == ok.shape:
                s[kk] = vv[ok]
        if "field" in s:
            s["field"] = dict(s["field"], W=s["field"]["W"][ok])
        Rm = s["R"] / r0
        j, w, inside = _node_weights(Rm, T.R)
        node = np.where(rng.random(len(Rm)) < w, j + 1, j)
        n = T.n
        if s["kind"] == "pm":
            tag = "gaia" if key == "gaia" else "hst"
            v = np.zeros((len(Rm), 2))
            for nd in np.unique(node):
                ii = np.where(node == nd)[0]
                cdf = np.cumsum(T.pm[nd].ravel()); cdf /= cdf[-1]
                cl = np.searchsorted(cdf, rng.random(ii.size))
                a, b = np.unravel_index(cl, (n, n))
                ed = T.edges(nd); dv = ed[1] - ed[0]
                v[ii, 0] = ed[a] + dv * rng.random(ii.size)
                v[ii, 1] = ed[b] + dv * rng.random(ii.size)
            mu = v / (K_PM * d / v0)
            sc, fl = e[f"s_{tag}"], e[f"f_{tag}"]
            a_, b_, c_ = (s["C"][:, 0] * sc**2 + fl**2, s["C"][:, 1] * sc**2, s["C"][:, 2] * sc**2 + fl**2)
            z1, z2 = rng.standard_normal((2, len(Rm)))
            l11 = np.sqrt(a_); l21 = b_ / l11; l22 = np.sqrt(np.maximum(c_ - l21**2, 1e-30))
            mu[:, 0] += l11 * z1
            mu[:, 1] += l21 * z1 + l22 * z2
            keep = rng.random(len(Rm)) < frac_field
            mu[keep] = s["u"][keep]
            s["u"] = mu
        else:
            v = np.zeros(len(Rm))
            for nd in np.unique(node):
                ii = np.where(node == nd)[0]
                cdf = np.cumsum(T.los[nd]); cdf /= cdf[-1]
                cl = np.searchsorted(cdf, rng.random(ii.size))
                ed = T.edges(nd); dv = ed[1] - ed[0]
                v[ii] = ed[cl] + dv * rng.random(ii.size)
            var = e["s_los"] ** 2 * s["C"] + e["f_los"] ** 2
            s["u"] = v * v0 + e["dv_los"] + np.sqrt(var) * rng.standard_normal(len(Rm))
    return out


def mock_positions(T, data, r0, v0, d, N_cl, n_f, err=None, seed=1):
    """Mock for the positional (star-count) likelihood. The Gaia set of `data` (loaded with
    positions=True) is replaced by a Poisson realisation: cluster stars with density
    N_cl s(R) c(R) and field stars with density n_f c(R) on [R_min,pos, R_max]. Each mock
    star borrows the error covariance, PA frame and field-mixture weights of a random real
    Gaia star at similar R; cluster velocities come from the table T, field velocities from
    the field model. Other datasets are mocked as in mock_like. Returns (mock, n_cl, n_field)."""
    import copy
    rng = np.random.default_rng(seed)
    e = dict(DEFAULT_ERR, **(err or {}))
    out = mock_like(T, data, r0, v0, d, err, seed=seed + 1000)
    s0 = data.sets["gaia"]
    pos = s0["pos"]
    G, H = _count_integrals(T, r0, pos)
    n1, n2 = rng.poisson(N_cl * G), rng.poisson(n_f * H)
    Rg = np.geomspace(pos["Rmin"], pos["Rmax"], 4000)
    c = _completeness_at(pos, Rg)
    hb = np.interp(Rg, *pos["hbar"]) if "hbar" in pos else 1.0     # uneven field (mean 1 over the area)

    def draw(dens, n):
        cdf = np.concatenate([[0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(Rg))])
        return np.interp(rng.random(n) * cdf[-1], cdf, Rg)
    R = np.concatenate([draw(2 * np.pi * Rg * c * sigma_shape(T, Rg, r0), n1), draw(2 * np.pi * Rg * c * hb, n2)])
    is_cl = np.r_[np.ones(n1, bool), np.zeros(n2, bool)]
    # borrow a real star among the 15 nearest in R
    order = np.argsort(s0["R"])
    Rs = s0["R"][order]
    k = np.clip(np.searchsorted(Rs, R) + rng.integers(-7, 8, R.size), 0, len(Rs) - 1)
    src = order[k]
    s = copy.deepcopy(s0)
    # the mock is drawn with the one magnitude-averaged c(R), so a mass-split of it must use that
    s["pos"].pop("src", None)
    for kk in ("C", "Cxy", "theta", "mag", "logLf", "cell"):
        s[kk] = s0[kk][src]
    s["R"] = R
    s["field"] = dict(s0["field"], W=s0["field"]["W"][src])
    sc, fl = e["s_gaia"], e["f_gaia"]
    u = np.zeros((R.size, 2))
    # cluster: from the table at the star's R (same scheme as mock_like)
    j, w, _ = _node_weights(R / r0, T.R)
    node = np.where(rng.random(R.size) < w, j + 1, j)
    n = T.n
    for nd in np.unique(node[is_cl]):
        ii = np.where(is_cl & (node == nd))[0]
        cdf = np.cumsum(T.pm[nd].ravel()); cdf /= cdf[-1]
        a, b = np.unravel_index(np.searchsorted(cdf, rng.random(ii.size)), (n, n))
        ed = T.edges(nd); dv = ed[1] - ed[0]
        u[ii, 0] = (ed[a] + dv * rng.random(ii.size)) / (K_PM * d / v0)
        u[ii, 1] = (ed[b] + dv * rng.random(ii.size)) / (K_PM * d / v0)
    # field: draw a component per star from its weights, in the (x, y) frame, rotate to (R, T)
    f = s["field"]
    fi = np.where(~is_cl)[0]
    cw = np.cumsum(f["W"][fi], 1)
    comp = (rng.random(fi.size)[:, None] > cw / cw[:, -1:]).sum(1)
    xy = np.array([rng.multivariate_normal(f["m"][q], f["T"][q]) for q in comp]).reshape(-1, 2)
    th = s["theta"][fi]
    u[fi, 0] = np.cos(th) * xy[:, 0] + np.sin(th) * xy[:, 1]
    u[fi, 1] = -np.sin(th) * xy[:, 0] + np.cos(th) * xy[:, 1]
    # errors (R, T frame)
    a_, b_, c_ = s["C"][:, 0] * sc**2 + fl**2, s["C"][:, 1] * sc**2, s["C"][:, 2] * sc**2 + fl**2
    z1, z2 = rng.standard_normal((2, R.size))
    l11 = np.sqrt(a_); l21 = b_ / l11; l22 = np.sqrt(np.maximum(c_ - l21**2, 1e-30))
    u[:, 0] += l11 * z1
    u[:, 1] += l21 * z1 + l22 * z2
    s["u"] = u
    out.sets["gaia"] = s
    return out, n1, n2
