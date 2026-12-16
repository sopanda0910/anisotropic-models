"""Axisymmetric kinematics of a rotating DF f(E, L, Lz) in a spherical potential
(monopole approximation, THEORY §10.4, T.28).

The potential is the spherical one solved from the orientation-averaged density (Mode II
with f_even). Density and all velocity moments are then computed from the FULL f at each
(r, theta), theta measured from the rotation axis. f depends on (E, L, Lz), all integrals of
motion of the spherical potential, so Jeans' theorem holds exactly; the only approximation
is that the flattened density's quadrupole and higher terms are left out of the potential
(an O(flattening) error in Phi, and its effect on the kinematics is second order).

Velocity coordinates at (r, theta): v_r = v cos(eta), v_theta = v sin(eta) cos(psi),
v_phi = v sin(eta) sin(psi), so Lz = r sin(theta) v sin(eta) sin(psi). f is even in v_r and
v_theta, so the moment tensor in (e_r, e_theta, e_phi) is diagonal plus the mean <v_phi>:
    rho, rho<v_r^2>, rho<v_theta^2>, rho<v_phi^2>, rho<v_phi>.
These are tabulated on (ln r, s = sin theta) (symmetric about the equator) and projected:
at each sky point, the Cartesian tensor rho <v_i v_j> and the mean flux rho <v_i> are
integrated along the line of sight, then combined over position angle in annuli exactly as
the data pipeline does (gcdf.observe):
    <v_T>_ann = int Sigma v_T dPA / int Sigma dPA,  sigma_T,obs^2 = <v_T^2>_ann - <v_T>_ann^2.
Sigma(R, PA) is no longer circular (flattening), so annuli are Sigma-weighted in PA.
"""
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .quad import eta_rule, v_rule


def moments_axisym(f_full, E_max, pot, r, s, nv=48, n_psi=32, eps_break=None):
    """Moments of f_full(E, L, Lz) at matching arrays r, s = sin(theta).
    Returns dict rho, rvr2, rvth2, rvph2, rvph (each rho * moment)."""
    r = np.atleast_1d(np.asarray(r, float)); s = np.broadcast_to(np.atleast_1d(s), r.shape)
    eta, deta = eta_rule()
    psi = (np.arange(n_psi) + 0.5) * 2 * np.pi / n_psi
    dpsi = 2 * np.pi / n_psi
    sp, cp = np.sin(psi), np.cos(psi)
    out = {k: np.zeros(r.shape) for k in ("rho", "rvr2", "rvth2", "rvph2", "rvph")}
    se, ce = np.sin(eta), np.cos(eta)
    for i, (ri, si) in enumerate(zip(r, s)):
        phi = float(pot.phi(ri))
        vmax = np.sqrt(max(2 * (E_max - phi), 0.0))
        if vmax == 0:
            continue
        v, dv = v_rule(vmax, nv, E_max - phi, eps_break)
        V = v[:, None, None]; SE = se[None, :, None]; SP = sp[None, None, :]
        E = np.broadcast_to(0.5 * V**2 + phi, (v.size, eta.size, n_psi))
        L = np.broadcast_to(ri * V * SE, E.shape)
        Lz = L * si * SP
        f = f_full(E, L, Lz)
        # d^3v = v^2 dv sin(eta) d eta d psi ; eta in [0, pi/2] doubled (f even in v_r)
        w = 2 * (v**2 * dv)[:, None, None] * (se * deta)[None, :, None] * dpsi
        fw = f * w
        vr2 = (V * ce[None, :, None]) ** 2
        vth = V * SE * cp[None, None, :]
        vph = V * SE * SP
        out["rho"][i] = fw.sum()
        out["rvr2"][i] = (fw * vr2).sum()
        out["rvth2"][i] = (fw * vth**2).sum()
        out["rvph2"][i] = (fw * vph**2).sum()
        out["rvph"][i] = (fw * vph).sum()
    return out


class AxisymTable:
    """Moment tables on (ln r, sin theta) for a rotating model; `rot` is any object with
    __call__(E, L, Lz) and E_max (RotatingDF, GeneralRotatingDF)."""

    def __init__(self, model, rot, n_r=90, n_s=13, nv=48, n_psi=32):
        rg = np.geomspace(model.r[1] * 10, model.r_t * 0.999, n_r)
        sg = np.sin(np.linspace(0, np.pi / 2, n_s))
        sg[0] = 0.0; sg[-1] = 1.0
        RR, SS = np.meshgrid(rg, sg, indexing="ij")
        mo = moments_axisym(rot, rot.E_max, model.pot, RR.ravel(), SS.ravel(), nv=nv, n_psi=n_psi,
                            eps_break=getattr(model.df, "eps_break", None))
        self.r_grid, self.s_grid = rg, sg
        self.raw = {k: v.reshape(RR.shape) for k, v in mo.items()}
        self.interp = {k: RegularGridInterpolator((np.log(rg), sg), v, bounds_error=False, fill_value=0.0)
                       for k, v in self.raw.items()}

    def __call__(self, key, r, s):
        """Interpolate the moment `key` at spherical radius r and s = sin(polar angle); zero outside the grid."""
        inside = (r > self.r_grid[0]) & (r < self.r_grid[-1])
        lr = np.log(np.clip(r, self.r_grid[0], self.r_grid[-1]))
        val = self.interp[key](np.stack([lr, np.clip(s, 0, 1)], -1))
        return np.where(inside, val, 0.0)


def project_axisym(table, R, incl_deg, n_pa=24, nz=300):
    """Annulus observables at sky radii R (model units) for the rotation axis inclined by
    incl_deg from the line of sight (axis in the y-z plane; z away from the observer).
    Returns dict: Sigma (azimuthal mean), sig_R, sig_T (about the annulus mean), vT, vR,
    sig_los (about the annulus mean), A_los, S_RR, S_TT, S_zz (total second moments),
    Sig_maj, Sig_min (Sigma along the projected major axis x and minor axis y, from the
    cos 2PA Fourier term; the projected rotation axis lies along y). Use `ellipticity` for
    isophotal eps(a) = 1 - b/a."""
    i = np.radians(incl_deg)
    n = np.array([0.0, np.sin(i), np.cos(i)])
    pa = (np.arange(n_pa) + 0.5) * 2 * np.pi / n_pa
    zmax = table.r_grid[-1]
    keys = ("Sigma", "sig_R", "sig_T", "vT", "vR", "sig_los", "A_los", "S_RR", "S_TT", "S_zz", "Sig_maj", "Sig_min", "vlos_ann")
    out = {k: np.zeros(len(R)) for k in keys}
    for k, Rk in enumerate(np.atleast_1d(R)):
        x = Rk * np.cos(pa); y = Rk * np.sin(pa)
        zp = np.geomspace(max(Rk, table.r_grid[0]) * 1e-4, zmax, nz)
        z = np.concatenate([-zp[::-1], [0.0], zp])
        X = np.broadcast_to(x[:, None], (n_pa, z.size)); Y = np.broadcast_to(y[:, None], X.shape)
        Z = np.broadcast_to(z[None, :], X.shape)
        P = np.stack([X, Y, Z], -1)
        r = np.linalg.norm(P, axis=-1)
        c = np.cross(np.broadcast_to(n, P.shape), P)
        Rc = np.linalg.norm(c, axis=-1)
        s = np.clip(Rc / np.maximum(r, 1e-300), 0, 1)
        e_r = P / np.maximum(r, 1e-300)[..., None]
        e_ph = c / np.maximum(Rc, 1e-300)[..., None]
        e_th = np.cross(e_ph, e_r)
        rho = table("rho", r, s)
        A = {key: table(key, r, s) for key in ("rvr2", "rvth2", "rvph2", "rvph")}
        # sky directions per PA
        eR = np.stack([np.cos(pa), np.sin(pa), 0 * pa], -1)[:, None, :]
        eT = np.stack([-np.sin(pa), np.cos(pa), 0 * pa], -1)[:, None, :]
        ez = np.array([0.0, 0.0, 1.0])[None, None, :]

        def second(a, b):
            """Density-weighted second moment of the velocity components along the directions a and b."""
            return (A["rvr2"] * (e_r * a).sum(-1) * (e_r * b).sum(-1)
                    + A["rvth2"] * (e_th * a).sum(-1) * (e_th * b).sum(-1)
                    + A["rvph2"] * (e_ph * a).sum(-1) * (e_ph * b).sum(-1))

        def first(a):
            return A["rvph"] * (e_ph * a).sum(-1)

        Sig = np.trapezoid(rho, z, axis=1)                       # (n_pa,)
        mom = {
            "RR": np.trapezoid(second(eR, eR), z, axis=1), "TT": np.trapezoid(second(eT, eT), z, axis=1),
            "zz": np.trapezoid(second(ez, ez), z, axis=1),
            "R": np.trapezoid(first(eR), z, axis=1), "T": np.trapezoid(first(eT), z, axis=1),
            "z": np.trapezoid(first(ez), z, axis=1),
        }
        W = Sig.sum()
        mean = {key: mom[key].sum() / W for key in mom}
        out["Sigma"][k] = Sig.mean()
        out["S_RR"][k], out["S_TT"][k], out["S_zz"][k] = mean["RR"], mean["TT"], mean["zz"]
        out["vR"][k], out["vT"][k], out["vlos_ann"][k] = mean["R"], mean["T"], mean["z"]
        out["sig_R"][k] = np.sqrt(max(mean["RR"] - mean["R"] ** 2, 0))
        out["sig_T"][k] = np.sqrt(max(mean["TT"] - mean["T"] ** 2, 0))
        out["sig_los"][k] = np.sqrt(max(mean["zz"] - mean["z"] ** 2, 0))
        # LOS rotation amplitude: least-squares sinusoid to the Sigma-weighted mean v_los(PA)
        vl = mom["z"] / np.maximum(Sig, 1e-300)
        Mx = np.stack([np.ones_like(pa), np.sin(pa), np.cos(pa)], -1)
        coef = np.linalg.lstsq(Mx * np.sqrt(Sig)[:, None], vl * np.sqrt(Sig), rcond=None)[0]
        out["A_los"][k] = np.hypot(coef[1], coef[2])
        a0 = Sig.mean(); a2 = 2 * np.mean(Sig * np.cos(2 * pa))
        out["Sig_maj"][k], out["Sig_min"][k] = a0 + a2, a0 - a2
    return out


def ellipticity(R, Sig_maj, Sig_min):
    """Isophotal ellipticity 1 - b/a at semi-major axes R: b solves Sig_min(b) = Sig_maj(a)."""
    lR = np.log(R)
    order = np.argsort(np.log(Sig_min))            # Sigma decreases outward
    lb = np.interp(np.log(Sig_maj), np.log(Sig_min)[order], lR[order])
    return 1 - np.exp(lb - lR)
