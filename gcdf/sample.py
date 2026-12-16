"""Monte Carlo sampling of a spherical DF: mock catalogues, LOSVDs, PM distributions.

sample(df, pot, N, r_max, rdf=None, seed)
  1. radii from the cumulative mass of rho(r) (rho from gcdf.moments on a log grid);
  2. at each radius, (v, eta) from the 2D density v^2 sin(eta) f(E, r v sin eta), by inverse
     CDF on a fine grid (the radius is snapped to the nearest of `nshell` shells; the
     velocity grid is rescaled to the local escape speed so the snapping error is tiny);
  3. random sign of v_r, uniform azimuth psi of the tangential velocity;
  4. for a rotating DF (gcdf.rotation.RotatingDF), accept with probability
     [1 + kappa R(Lz/L)] / (1 + |kappa|), with the rotation axis along +z.
Returns a dict of Cartesian positions and velocities (x, y, z, vx, vy, vz) in model units.
Observers looking along +z see the sky in (x, y) and v_los = vz.
"""
import numpy as np
from .moments import moments


def sample(df, pot, N, r_max, r_min=None, rdf=None, nshell=200, nv=200, neta=100, seed=None):
    """Draw N stars from df(E, L) in the potential pot, between r_min and r_max (model units).

    Radii come from the density, speeds and angles from f at the nearest of nshell radii (nv x neta cells).
    rdf: optional rotating part (gcdf.rotation). Returns a dictionary of positions x, y, z and velocities vx, vy, vz.
    """
    rng = np.random.default_rng(seed)
    r_min = r_min or r_max * 1e-5
    # 1. radii
    rg = np.geomspace(r_min, r_max, 600)
    rho = moments(df, pot, rg)["rho"]
    dm = 4 * np.pi * rg**3 * rho                       # dM/dln r
    cm = np.concatenate([[0], np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(np.log(rg)))])
    cm /= cm[-1]
    n_try = int(N * (1 + (abs(rdf.kappa) if rdf is not None else 0)) * 1.1) + 100
    out = {k: [] for k in ("x", "y", "z", "vx", "vy", "vz")}
    shells = np.geomspace(r_min, r_max, nshell)
    while sum(len(a) for a in out["x"]) < N:
        lr = np.interp(rng.random(n_try), cm, np.log(rg))
        r = np.exp(lr)
        idx = np.clip(np.searchsorted(np.log(shells), lr), 0, nshell - 1)
        v = np.empty(n_try); eta = np.empty(n_try)
        for k in np.unique(idx):
            sel = np.where(idx == k)[0]
            rk = shells[k]
            phi = float(pot.phi(rk))
            vmax = np.sqrt(max(2 * (df.E_max - phi), 0))
            vv = (np.arange(nv) + 0.5) / nv * vmax
            ee = (np.arange(neta) + 0.5) / neta * (np.pi / 2)
            V, ETA = np.meshgrid(vv, ee, indexing="ij")
            p = V**2 * np.sin(ETA) * df(0.5 * V**2 + phi, rk * V * np.sin(ETA))
            p = np.clip(p, 0, None).ravel()
            cdf = np.cumsum(p); cdf /= cdf[-1]
            j = np.searchsorted(cdf, rng.random(sel.size))
            iv, ie = np.unravel_index(j, (nv, neta))
            # jitter within cells, then rescale to the star's own escape speed
            vstar = (iv + rng.random(sel.size)) / nv * vmax
            vmax_r = np.sqrt(np.maximum(2 * (df.E_max - pot.phi(r[sel])), 0))
            v[sel] = vstar * vmax_r / vmax
            eta[sel] = (ie + rng.random(sel.size)) / neta * (np.pi / 2)
        sgn = np.where(rng.random(n_try) < 0.5, 1.0, -1.0)
        vr = sgn * v * np.cos(eta)
        vt = v * np.sin(eta)
        psi = rng.random(n_try) * 2 * np.pi
        # position direction
        ct = rng.uniform(-1, 1, n_try); st = np.sqrt(1 - ct**2); ph = rng.random(n_try) * 2 * np.pi
        er = np.stack([st * np.cos(ph), st * np.sin(ph), ct], -1)
        eth = np.stack([ct * np.cos(ph), ct * np.sin(ph), -st], -1)
        eph = np.stack([-np.sin(ph), np.cos(ph), np.zeros_like(ph)], -1)
        vth = vt * np.cos(psi); vph = vt * np.sin(psi)
        vel = vr[:, None] * er + vth[:, None] * eth + vph[:, None] * eph
        pos = r[:, None] * er
        keep = np.ones(n_try, bool)
        if rdf is not None:
            L = r * vt
            Lz = pos[:, 0] * vel[:, 1] - pos[:, 1] * vel[:, 0]
            w = (1 + rdf.kappa * rdf.R(rdf.x(L, Lz))) / (1 + abs(rdf.kappa))
            keep = rng.random(n_try) < w
        for k, arr in zip(("x", "y", "z"), pos[keep].T):
            out[k].append(arr)
        for k, arr in zip(("vx", "vy", "vz"), vel[keep].T):
            out[k].append(arr)
    return {k: np.concatenate(v)[:N] for k, v in out.items()}
