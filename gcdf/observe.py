"""Model -> observables, matched to how the data pipeline measures them (THEORY §12.1).

Definitions (scripts/gcdata.py, docs/DATA.md):
  * Gaia / HST proper motions: in each annulus one mean (mu_R, mu_T) is fitted and the
    dispersions (sigma_R, sigma_T) are about that mean. HST relative PMs also have
    solid-body rotation removed by the plate transformations, and their annulus mean is
    subtracted as well, so they measure the same "about the mean" dispersion.
  * LOS profile (prof_los): dispersion about the annulus mean only, so it includes the
    PA-dependent rotation pattern. LOS rotation (rot_los): v = v0 + A sin(PA - PA0).

For a rotating DF f = f_even + f_odd the odd part adds nothing to second moments, so with
the even part's projected second moments S_ij(R) (gcdf.project) and the projected mean
streaming v_bar(R, PA) (gcdf.rotation.project_rotation): the second moment of all stars
in the annulus about the annulus mean is <v_T^2>_ann - <v_T>_ann^2. The first term is the
even part's S_TT(R), which is azimuthally symmetric (the odd part adds no second moment),
and the second is the PA-average of v_bar_T. Any PA variation of v_bar_T therefore stays
in the measured dispersion, as it does in the data. Exactly:
    sigma_T,obs^2  = S_TT(R) - <v_bar_T>_ann^2,
    sigma_R,obs^2  = S_RR(R) - <v_bar_R>_ann^2   (<v_bar_R>_ann = 0 by symmetry),
    sigma_los,prof^2 = S_zz(R) - <v_bar_los>_ann^2  (= S_zz: the sinusoid averages to 0),
    A_los(R)       = first Fourier amplitude of v_bar_los(R, PA),
    s_rot^2        = S_zz(R) - A_los^2/2   (dispersion about the fitted sinusoid).
These are exact moment identities for annuli of zero width; finite bin widths are handled
by evaluating at the bin's median radius (as the data files report R).

Scales: model lengths are in r0 and velocities in sigma (DF units). Physical observables:
    R [arcmin] = R_model * r0_arcmin,   v [km/s] = v_model * v0,
    mu [mas/yr] = v [km/s] / (4.7405 d [kpc]).
"""
import os
import numpy as np
import pandas as pd

from .rotation import streaming_table, project_rotation
from .axisym import AxisymTable, project_axisym, ellipticity

K_PM = 4.740470446
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INTERIM = os.path.join(ROOT, "data", "interim")


# ------------------------------------------------------------------ model side
class ShapeCurves:
    """Projected observables of one shape model (model units) on a log R grid, for fast
    rescaling. Attributes: R, sig_R, sig_T (about the annulus mean), sig_pmR_tot,
    sig_pmT_tot (total second moments), sig_los (profile definition), vT (annulus-mean
    tangential streaming, >= 0 for the sense of rotation), vR, A_los, Sigma."""

    def __init__(self, model, rot=None, incl_deg=None, R=None, n_pa=16, n_r_table=70,
                 n_s=11, nz=300, table=None, method=None):
        """method: "spherical" (even part spherical: S_ij from gcdf.project, streaming from
        the odd part; exact for RotatingDF) or "axisym" (full f(E, L, Lz) in the spherical
        potential, gcdf.axisym; required when the even-in-Lz part is not spherical, e.g. the
        rigid/differential rotators). Default: axisym for GeneralRotatingDF, else spherical.
        `table`: a precomputed make_table(...) (spherical) or AxisymTable (axisym)."""
        if method is None:
            method = "axisym" if (rot is not None and hasattr(rot, "H")) else "spherical"
        self.method = method
        if method == "axisym":
            self._init_axisym(model, rot, incl_deg, R, n_pa, nz, table)
            return
        R = np.geomspace(model.r[1] * 10, model.r_t * 0.9, 60) if R is None else np.asarray(R, float)
        self.R = R
        p = model.project(R)
        self.Sigma = p["Sigma"]
        self.sig_pmR_tot, self.sig_pmT_tot, self.sig_los_tot = p["sig_pmR"], p["sig_pmT"], p["sig_los"]
        self.vT = np.zeros_like(R); self.vR = np.zeros_like(R); self.A_los = np.zeros_like(R)
        self.vlos_ann = np.zeros_like(R)
        self.incl_deg = incl_deg
        if rot is not None:
            incl = np.radians(incl_deg)
            if table is None:
                table = make_table(model, rot, n_r_table, n_s)
            rg, table, rho_g = table
            pa = (np.arange(n_pa) + 0.5) * 2 * np.pi / n_pa
            for k, Rk in enumerate(R):
                x, y = Rk * np.cos(pa), Rk * np.sin(pa)
                _, vx, vy, vl = project_rotation(table, rg, rho_g, x, y, incl, nz=nz)
                vT = -np.sin(pa) * vx + np.cos(pa) * vy
                vR = np.cos(pa) * vx + np.sin(pa) * vy
                self.vT[k], self.vR[k] = vT.mean(), vR.mean()
                self.vlos_ann[k] = vl.mean()
                c, s = np.mean(vl * np.cos(pa)), np.mean(vl * np.sin(pa))
                self.A_los[k] = 2 * np.hypot(c, s)
        self.eps = np.zeros_like(R)
        # Near the tidal edge Sigma -> 0 and the streaming/density ratio becomes noisy; a mean
        # velocity can never exceed the rms speed in that direction (|<v>| <= sqrt(<v^2>), and
        # a sinusoid's amplitude <= sqrt(2) rms), so enforce those bounds.
        self.vT = np.minimum(self.vT, self.sig_pmT_tot)
        self.vR = np.clip(self.vR, -self.sig_pmR_tot, self.sig_pmR_tot)
        self.A_los = np.minimum(self.A_los, np.sqrt(2) * self.sig_los_tot)
        self.sig_T = np.sqrt(np.maximum(self.sig_pmT_tot**2 - self.vT**2, 0))
        self.sig_R = np.sqrt(np.maximum(self.sig_pmR_tot**2 - self.vR**2, 0))
        self.sig_los = np.sqrt(np.maximum(self.sig_los_tot**2 - self.vlos_ann**2, 0))
        self.s_rot = np.sqrt(np.maximum(self.sig_los_tot**2 - 0.5 * self.A_los**2, 0))
        self.r_half = model.r_half
        self.r_t = model.r_t

    def _init_axisym(self, model, rot, incl_deg, R, n_pa, nz, table):
        """Observable curves of a rotating model seen at inclination incl_deg (degrees; 90 = edge-on)."""
        R = np.geomspace(model.r[1] * 10, model.r_t * 0.9, 60) if R is None else np.asarray(R, float)
        self.R, self.incl_deg = R, incl_deg
        tab = table if table is not None else AxisymTable(model, rot)
        o = project_axisym(tab, R, incl_deg if incl_deg is not None else 90.0, n_pa=max(n_pa, 24), nz=nz)
        self.Sigma = o["Sigma"]
        self.sig_R, self.sig_T, self.sig_los = o["sig_R"], o["sig_T"], o["sig_los"]
        self.vT, self.vR, self.A_los, self.vlos_ann = np.abs(o["vT"]), o["vR"], o["A_los"], o["vlos_ann"]
        self.sig_pmR_tot, self.sig_pmT_tot, self.sig_los_tot = np.sqrt(o["S_RR"]), np.sqrt(o["S_TT"]), np.sqrt(o["S_zz"])
        self.s_rot = np.sqrt(np.maximum(o["S_zz"] - 0.5 * self.A_los**2, 0))
        self.eps = ellipticity(R, o["Sig_maj"], o["Sig_min"])
        self.r_half, self.r_t = model.r_half, model.r_t

    def at(self, R_model, key):
        """Interpolate a curve (log R) at model radii; zero beyond the last grid radius
        (outside the model's tidal edge there are no stars)."""
        R_model = np.asarray(R_model, float)
        v = np.interp(np.log(R_model), np.log(self.R), getattr(self, key))
        return np.where(R_model <= self.R[-1], v, 0.0)


def make_table(model, rot, n_r_table=70, n_s=11):
    """Streaming table (r grid, interpolator, rho on the grid) for ShapeCurves; reusable
    across inclinations."""
    rg = np.geomspace(model.r[1] * 10, model.r_t * 0.999, n_r_table)
    return rg, streaming_table(rot, model.pot, rg, n_s=n_s), model.moments(rg)["rho"]


class Scales:
    """Physical scaling: r0 [arcmin], v0 [km/s], distance d [kpc]."""

    def __init__(self, r0_arcmin, v0_kms, d_kpc):
        self.r0, self.v0, self.d = r0_arcmin, v0_kms, d_kpc

    def kms_per_masyr(self):
        return K_PM * self.d

    def mass_msun(self, model_mass):
        """Mass in M_sun for a model mass in units sigma^2 r0 / G."""
        G = 4.30091e-3  # pc (km/s)^2 / M_sun
        r0_pc = self.r0 * self.d * 1e3 * np.pi / (180 * 60)
        return model_mass * self.v0**2 * r0_pc / G


def predict(curves, scales, R_arcmin, key, unit="kms"):
    """Observable `key` at physical radii R_arcmin; velocities in km/s or mas/yr."""
    v = curves.at(np.asarray(R_arcmin) / scales.r0, key) * scales.v0
    if unit == "masyr":
        v = v / scales.kms_per_masyr()
    return v


# ------------------------------------------------------------------ data side
def load_profiles(name, r_max_frac_rt=0.5, include_faint=False):
    """Binned profiles of a cluster from data/interim (see docs/DATA.md), as a dict of
    DataFrames with columns R [arcmin], value, err, unit, key, plus the reference
    parameters. PMs are kept in mas/yr (distance is a fit parameter); LOS in km/s.
    Bins beyond r_max_frac_rt * r_t (escapers, tides, collapsing counts) are dropped.
    Each set carries a `tracer` tag (gaia, hst_bright, hst_faint, los) so that multi-mass
    models can use the component matching that sample's stellar mass. include_faint adds the
    HST faint-star profiles (only meaningful with multi-mass models)."""
    import sys
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    import gcdata
    par = gcdata.cluster_params(name)
    g = par["gaia_name"]
    r_cut = r_max_frac_rt * par["rt_arcmin"]
    out = {"params": par, "sets": []}

    def add(fname, R, cols, key, unit, label, tracer):
        """Append one binned profile from data/interim, if the file exists and has finite points inside r_cut."""
        path = os.path.join(INTERIM, fname)
        if not os.path.exists(path):
            return
        d = pd.read_csv(path)
        Rv = d[R].to_numpy()
        keep = (Rv < r_cut) & np.isfinite(d[cols[0]].to_numpy()) & np.isfinite(d[cols[1]].to_numpy())
        if keep.sum() == 0:
            return
        out["sets"].append(dict(label=label, key=key, unit=unit, tracer=tracer, R=Rv[keep],
                                value=d[cols[0]].to_numpy()[keep], err=d[cols[1]].to_numpy()[keep]))

    add(f"{g}_prof_gaia.csv", "R", ("sR", "e_sR"), "sig_R", "masyr", "Gaia sigma_R", "gaia")
    add(f"{g}_prof_gaia.csv", "R", ("sT", "e_sT"), "sig_T", "masyr", "Gaia sigma_T", "gaia")
    add(f"{g}_prof_gaia.csv", "R", ("mT", "e_mT"), "vT", "masyr", "Gaia <v_T>", "gaia")
    add(f"{g}_prof_hst.csv", "R", ("sR", "e_sR"), "sig_R", "masyr", "HST sigma_R", "hst_bright")
    add(f"{g}_prof_hst.csv", "R", ("sT", "e_sT"), "sig_T", "masyr", "HST sigma_T", "hst_bright")
    if include_faint:
        add(f"{g}_prof_hst_faint.csv", "R", ("sR", "e_sR"), "sig_R", "masyr", "HST faint sigma_R", "hst_faint")
        add(f"{g}_prof_hst_faint.csv", "R", ("sT", "e_sT"), "sig_T", "masyr", "HST faint sigma_T", "hst_faint")
    add(f"{g}_prof_los.csv", "R", ("s", "e_s"), "sig_los", "kms", "LOS sigma", "los")
    add(f"{g}_rot_los.csv", "R", ("A", "e_A"), "A_los", "kms", "LOS rotation A", "los")
    return out


# ------------------------------------------------------------------ binned fit of the scales
def chi2(curves, scales, data, floor=0.02, sign_vT=None, use=None):
    """Chi^2 of binned data for given scales. `curves`: one ShapeCurves, or a dict
    {tracer: ShapeCurves} (multi-mass: one per observed sample's mass component). `floor`: fractional systematic error added in
    quadrature. Mean-velocity data (vT) are compared in absolute value unless `sign_vT`
    (+1/-1) is given (the sense of rotation is a free sign in spherical models)."""
    tot = 0.0
    parts = {}
    for s in data["sets"]:
        if use is not None and s["label"] not in use:
            continue
        cur = curves[s.get("tracer", "gaia")] if isinstance(curves, dict) else curves
        m = predict(cur, scales, s["R"], s["key"], s["unit"])
        val = s["value"]
        if s["key"] == "vT":
            val = np.abs(val) if sign_vT is None else sign_vT * val
        err = np.hypot(s["err"], floor * np.abs(val))
        c = float(np.sum(((m - val) / err) ** 2))
        parts[s["label"]] = (c, len(val))
        tot += c
    return tot, parts


def fit_scales(curves, data, d_prior=None, floor=0.02, use=None, x0=None):
    """Minimise chi^2 over (r0, v0, d) with a Gaussian distance prior (catalogue D, eD).
    Returns (Scales, chi2_total, parts, n_data)."""
    from scipy.optimize import minimize
    par = data["params"]
    D, eD = (par["D"], max(par["eD"], 0.02 * par["D"])) if d_prior is None else d_prior
    # starting guess: r0 from r_h, v0 from the outermost-to-inner dispersion level
    c0 = curves[next(iter(curves))] if isinstance(curves, dict) else curves
    r0_guess = par["rhl_arcmin"] / c0.r_half if x0 is None else x0[0]
    v_guess = par["sig0"] / max(c0.sig_los_tot[0], 1e-3) if x0 is None else x0[1]

    def f(t):
        sc = Scales(np.exp(t[0]), np.exp(t[1]), t[2])
        c, _ = chi2(curves, sc, data, floor, use=use)
        return c + ((t[2] - D) / eD) ** 2

    best = None
    for fr in (0.5, 1.0, 2.0):
        t0 = np.array([np.log(r0_guess * fr), np.log(v_guess), D])
        r = minimize(f, t0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-3, maxiter=4000))
        if best is None or r.fun < best.fun:
            best = r
    sc = Scales(np.exp(best.x[0]), np.exp(best.x[1]), best.x[2])
    c, parts = chi2(curves, sc, data, floor, use=use)
    n = sum(p[1] for p in parts.values())
    return sc, c, parts, n
