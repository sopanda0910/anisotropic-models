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
               gaia_glim=19.0, los_vfield=40.0, dedup=True, positions=False, c_min=0.5):
    """Assemble per-star data from data/interim (formats: docs/DATA.md).

    Gaia: pass_kin stars (quality cuts), field density from the XD model (logLf), cells =
      the XD radial-bin x PA-sector cells. Stars cross-matched to HST are dropped when HST
      is used (dedup) so no star is counted twice.
    HST: pass_q stars of the chosen sample ('bright', 'faint', 'all'); relative PMs; field
      density logLf from the pipeline; cells = 6 radial bins.
    LOS: Baumgardt 'mem' stars without binary flag; field = broad Gaussian (los_vfield km/s)
      around the systemic velocity; one cell.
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
    hst_ids = set()
    if "hst" in use and os.path.exists(os.path.join(I, f"{g}_hst.csv.gz")):
        h = pd.read_csv(os.path.join(I, f"{g}_hst.csv.gz"))
        sel = h["pass_q"].astype(bool) & (h["R"] < Rmax)
        if hst_sample in ("bright", "faint"):
            sel &= h[hst_sample].astype(bool)
        h = h[sel & np.isfinite(h[["muR", "muT", "cRR", "cTT", "logLf"]]).all(1)]
        edges = np.quantile(h["R"], np.linspace(0, 1, 7))
        cell = np.clip(np.searchsorted(edges, h["R"].values) - 1, 0, 5)
        sets["hst"] = dict(R=h["R"].values, u=h[["muR", "muT"]].values,
                           C=h[["cRR", "cRT", "cTT"]].values, logLf=h["logLf"].values,
                           cell=cell, n_cell=6, kind="pm", mag=h["m606"].values,
                           xy=60.0 * h[["x", "y"]].values, uxy=h[["mux", "muy"]].values,
                           Cxy=h[["cxx", "cxy", "cyy"]].values)
        xm = os.path.join(I, f"{g}_hst_gaia_xmatch.csv.gz")
        if dedup and os.path.exists(xm):
            hst_ids = set(pd.read_csv(xm, usecols=["source_id"])["source_id"])
    if "gaia" in use:
        d = pd.read_csv(os.path.join(I, f"{g}_gaia.csv.gz"))
        sel = d["pass_kin"].astype(bool) & (d["R"] < Rmax) & (d["phot_g_mean_mag"] < gaia_glim)
        if hst_ids:
            sel &= ~d["source_id"].isin(hst_ids)
        d = d[sel & np.isfinite(d[["muR", "muT", "cRR", "cTT", "logLf"]]).all(1)]
        pos = None
        if positions:
            comp = gaia_completeness(name, gaia_glim)
            ok = comp["c"] >= c_min
            # first bin from which all further bins (inside Rmax) pass
            inside = comp["R_hi"] <= Rmax * 1.0001
            bad = np.where(~ok & inside)[0]
            i0 = bad.max() + 1 if bad.size else 0
            Rmin_pos = float(comp["R_lo"][i0])
            d = d[d["R"] >= Rmin_pos]
            pos = dict(Rmin=Rmin_pos, Rmax=float(Rmax), R_lo=comp["R_lo"].values,
                       R_hi=comp["R_hi"].values, c=comp["c"].values)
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
        sets["los"] = dict(R=l["R"].values, u=l["v_rel"].values, C=l["ev"].values ** 2,
                           logLf=None, vfield=los_vfield, cell=np.zeros(len(l), int), n_cell=1,
                           kind="los", mag=l["G"].values, xy=60.0 * l[["x", "y"]].values)
    return StarData(sets, p)


def gaia_completeness(name, glim=19.0, nbin=40, refresh=False):
    """Astrometric completeness c(R): the fraction of all Gaia sources with a PM and
    G < glim in the downloaded cone that pass the astrometric quality cuts 1-7 of
    scripts/prepare_gaia.py (pass_astrom), in log-spaced radial bins. The parallax cut
    (cut 9) is NOT part of c: it removes foreground field stars, not members, and only
    rescales the (free) field density. Cached as data/interim/<name>_gaia_completeness.csv.
    Assumes members and field stars at the same R pass the quality cuts equally often (both
    are limited by crowding). Sources with no 5/6-parameter solution at all are not in the
    cone either, so c overestimates completeness where detection itself fails (the core);
    the positional term is therefore used only where c is high."""
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    import gcdata
    import prepare_gaia as PG
    p = gcdata.cluster_params(name)
    g = p["gaia_name"]
    out = os.path.join(ROOT, "data", "interim", f"{g}_gaia_completeness.csv")
    if os.path.exists(out) and not refresh:
        return pd.read_csv(out)
    raw = PG.load(p)
    raw = raw[raw["phot_g_mean_mag"] < glim].copy()
    PG.quality_cuts(raw, glim, 3.0, 0.02, p)
    ra0, de0 = np.radians(p["ra0"]), np.radians(p["dec0"])
    ra, de = np.radians(raw["ra"].values), np.radians(raw["dec"].values)
    cosd = np.sin(de0) * np.sin(de) + np.cos(de0) * np.cos(de) * np.cos(ra - ra0)
    R = np.degrees(np.arccos(np.clip(cosd, -1, 1))) * 60.0
    passed = raw["pass_astrom"].values.astype(bool)
    edges = np.geomspace(max(R[R > 0].min(), 0.05), R.max(), nbin + 1)
    n_all = np.histogram(R, edges)[0]
    n_ok = np.histogram(R[passed], edges)[0]
    c = np.where(n_all > 0, n_ok / np.maximum(n_all, 1), 0.0)
    tab = pd.DataFrame(dict(R_lo=edges[:-1], R_hi=edges[1:], n_all=n_all, n_pass=n_ok, c=c))
    tab.to_csv(out, index=False)
    return tab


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
    Rc = np.sqrt(pos["R_lo"] * pos["R_hi"])
    return np.interp(np.log(R), np.log(Rc), pos["c"])


def _count_integrals(T, r0, pos, n=600):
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
    det = a * c - b * b
    q = (c * dx * dx - 2 * b * dx * dy + a * dy * dy) / det
    return -0.5 * q - np.log(2 * np.pi) - 0.5 * np.log(det)


def p_cluster_pm(T, R_model, u, C, k, chunk=4000):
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
DEFAULT_ERR = dict(s_gaia=1.0, f_gaia=0.01, s_hst=1.0, f_hst=0.0, s_los=1.0, f_los=0.0, dv_los=0.0)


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
    under '<set>_global'). Used to locate where in R a model gains or loses."""
    e = dict(DEFAULT_ERR, **(err or {}))
    out, qs = {}, {}
    for key, s in data.sets.items():
        Rm = s["R"] / r0
        if s["kind"] == "pm":
            tag = "gaia" if key == "gaia" else "hst"
            sc, fl = e[f"s_{tag}"], e[f"f_{tag}"]
            C = s["C"] * np.array([sc**2, sc**2, sc**2])[None] + np.array([fl**2, 0, fl**2])[None]
            k = K_PM * d / v0
            pc = p_cluster_pm(T, Rm, s["u"], C, k)
            lf = field_logpdf_gaia(s, sc, fl) if "field" in s else s["logLf"]
        else:
            var = e["s_los"] ** 2 * s["C"] + e["f_los"] ** 2
            u = s["u"] - e["dv_los"]
            pc = p_cluster_los(T, Rm, u, var, 1.0 / v0)
            sf2 = s["vfield"] ** 2 + var
            lf = -0.5 * u * u / sf2 - 0.5 * np.log(2 * np.pi * sf2)
        if s.get("pos") is not None:
            G, H = _count_integrals(T, r0, s["pos"])
            m_ = np.max(lf)
            a = sigma_shape(T, s["R"], r0) * pc * np.exp(-m_)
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
        lp = -0.5 * ((d - P["D"]) / max(P["eD"], 0.02 * P["D"])) ** 2
    total = sum(out.values()) + lp
    if return_q:
        return total, out, qs
    return (total, out) if per_set else total


def fit_scales(T, data, x0=None, free=("r0", "v0", "d", "s_gaia", "s_hst", "s_los", "dv_los"),
               fixed=None, d_prior=True, maxiter=600, polish=False):
    """Maximise loglike over the scale/nuisance parameters for a fixed model table.
    Add "dx", "dy" to `free` to fit the cluster centre (arcsec offsets from the catalogue
    centre, see recentre). Returns (best dict, max loglike, per-set loglike)."""
    from scipy.optimize import minimize
    P = data.params
    keys = [k for k in free if not (k.endswith("hst") and "hst" not in data.sets)
            and not ((k.endswith("los")) and "los" not in data.sets)]
    fixed = dict(fixed or {})
    start = dict(r0=P["rc_arcmin"], v0=P["sig0"], d=P["D"], s_gaia=1.0, s_hst=1.0, s_los=1.0, dv_los=0.0,
                 dx=0.0, dy=0.0)
    if x0:
        start.update(x0)
    logk = {"r0", "v0", "d", "s_gaia", "s_hst", "s_los"}

    def unpack(x):
        par = dict(start, **fixed)
        for k, v in zip(keys, x):
            par[k] = np.exp(v) if k in logk else v
        return par

    centre_free = ("dx" in keys) or ("dy" in keys) or fixed.get("dx", 0) or fixed.get("dy", 0)

    def nll(x):
        par = unpack(x)
        err = {k: par[k] for k in ("s_gaia", "s_hst", "s_los", "dv_los")}
        dat = recentre(data, par["dx"], par["dy"]) if centre_free else data
        return -loglike(T, dat, par["r0"], par["v0"], par["d"], err, d_prior=d_prior)

    x = np.array([np.log(start[k]) if k in logk else start[k] for k in keys])
    # L-BFGS-B with central finite differences (the profiled likelihood is smooth: eta is
    # solved to machine precision). Restarted from its own result until it stops improving;
    # an optional Nelder-Mead polish (polish=True) guards against a poor gradient.
    f_best = np.inf
    for _ in range(4):
        res = minimize(nll, x, method="L-BFGS-B", jac="3-point",
                       options=dict(maxiter=maxiter, ftol=1e-13, gtol=1e-5))
        x = res.x
        if f_best - res.fun < 0.01:
            f_best = min(f_best, res.fun)
            break
        f_best = res.fun
    if polish:
        res2 = minimize(nll, x, method="Nelder-Mead",
                        options=dict(maxiter=200 * len(x), xatol=1e-5, fatol=1e-4, adaptive=True))
        if res2.fun < f_best:
            x = res2.x
    best = unpack(x)
    err = {k: best[k] for k in ("s_gaia", "s_hst", "s_los", "dv_los")}
    dat = recentre(data, best["dx"], best["dy"]) if centre_free else data
    tot, parts = loglike(T, dat, best["r0"], best["v0"], best["d"], err, d_prior=d_prior, per_set=True)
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

    def draw(dens, n):
        cdf = np.concatenate([[0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(Rg))])
        return np.interp(rng.random(n) * cdf[-1], cdf, Rg)
    R = np.concatenate([draw(2 * np.pi * Rg * c * sigma_shape(T, Rg, r0), n1), draw(2 * np.pi * Rg * c, n2)])
    is_cl = np.r_[np.ones(n1, bool), np.zeros(n2, bool)]
    # borrow a real star among the 15 nearest in R
    order = np.argsort(s0["R"])
    Rs = s0["R"][order]
    k = np.clip(np.searchsorted(Rs, R) + rng.integers(-7, 8, R.size), 0, len(Rs) - 1)
    src = order[k]
    s = copy.deepcopy(s0)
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
