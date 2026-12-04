"""Present-day mass function bins for multi-mass models, and tracer masses (THEORY §14.2).

present_day_mf: main sequence (MS) up to the turn-off mass m_TO as a broken power law
dN/dm ~ m^-a_low (0.1-0.5) and m^-a_high (0.5-m_TO); remnants from a Kroupa (2001) IMF
(slope 2.3 above 0.5 M_sun) normalised to the MS at m_TO (dN/dm continuous there), evolved:
  white dwarfs   0.85-8 M_sun  -> m_WD = 0.109 m_i + 0.394 (Kalirai et al. 2008), all retained;
  neutron stars  8-20 M_sun    -> 1.4 M_sun, retention fraction f_NS (natal kicks: small);
  black holes    20-100 M_sun  -> 0.3 m_i (crude), retention f_BH (default 0).
Escape of low-mass stars flattens the present-day MS (a_low, a_high free in fits). The bins
are chosen so that the observed tracers (turn-off/giants ~0.8, HST faint MS ~0.6) each have
their own component.

tracer_mass: mean stellar mass of an observed sample from its magnitudes, using a linear
old-population MS mass-luminosity relation below the turn-off,
  m = m_TO - 0.085 (M - M_TO),  M_TO = 4.0 (F606W ~ V ~ G), clipped to [0.1, m_TO],
and m_TO for stars brighter than the turn-off (subgiants/giants). Crude (no metallicity,
extinction neglected); adequate for assigning samples to mass bins. Replace with isochrones
for quantitative work.
"""
import numpy as np

MS_EDGES = (0.1, 0.3, 0.5, 0.65, 0.75)
WD_EDGES = (0.5, 0.65, 0.8, 1.4)


def present_day_mf(a_low=0.5, a_high=1.5, m_TO=0.85, f_NS=0.05, f_BH=0.0, ms_edges=MS_EDGES,
                   wd_edges=WD_EDGES, n_int=4000):
    """Return (mj, Mj, kind): mean mass and total mass (arbitrary normalisation) per bin."""
    edges = np.array(list(ms_edges) + [m_TO])

    def ms_dndm(m):
        m = np.asarray(m, float)
        k = 0.5 ** (-a_low) / 0.5 ** (-a_high)            # continuity at 0.5
        return np.where(m < 0.5, m ** (-a_low), k * m ** (-a_high))

    mj, Mj, kind = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = np.linspace(lo, hi, n_int)
        dn = ms_dndm(m)
        N = np.trapezoid(dn, m); M = np.trapezoid(m * dn, m)
        mj.append(M / N); Mj.append(M); kind.append("MS")
    # remnants: Kroupa IMF slope 2.3 above m_TO, matched to the MS dN/dm at m_TO
    norm = float(ms_dndm(m_TO)) / m_TO ** (-2.3)
    mi = np.geomspace(m_TO, 100.0, 20000)
    dn = norm * mi ** (-2.3)
    wd = mi < 8.0
    m_wd = 0.109 * mi + 0.394
    for lo, hi in zip(wd_edges[:-1], wd_edges[1:]):
        sel = wd & (m_wd >= lo) & (m_wd < hi)
        if sel.sum() > 2:
            N = np.trapezoid(dn[sel], mi[sel]); M = np.trapezoid((m_wd * dn)[sel], mi[sel])
            if N > 0:
                mj.append(M / N); Mj.append(M); kind.append("WD")
    ns = (mi >= 8) & (mi < 20)
    if f_NS > 0:
        N = f_NS * np.trapezoid(dn[ns], mi[ns])
        mj.append(1.4); Mj.append(1.4 * N); kind.append("NS")
    bh = mi >= 20
    if f_BH > 0:
        N = f_BH * np.trapezoid(dn[bh], mi[bh]); Mbh = f_BH * np.trapezoid(0.3 * mi[bh] * dn[bh], mi[bh])
        mj.append(Mbh / N); Mj.append(Mbh); kind.append("BH")
    return np.array(mj), np.array(Mj), kind


def mass_from_absmag(M, m_TO=0.85, M_TO=4.0, slope=0.085):
    return np.clip(m_TO - slope * (np.asarray(M, float) - M_TO), 0.1, m_TO)


def tracer_masses(name, m_TO=0.85):
    """Mean stellar mass of each observed sample of a cluster (keys match load_profiles'
    'tracer' field): 'los', 'gaia', 'hst_bright', 'hst_faint'."""
    import os
    import sys
    import pandas as pd
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    sys.path.insert(0, os.path.join(root, "scripts"))
    import gcdata
    p = gcdata.cluster_params(name)
    dm = 5 * np.log10(p["D"] * 100)
    g = p["gaia_name"]
    I = os.path.join(root, "data", "interim")
    out = {}
    try:
        h = pd.read_csv(os.path.join(I, f"{g}_hst.csv.gz"), usecols=["m606", "bright", "faint"])
        for key, col in (("hst_bright", "bright"), ("hst_faint", "faint")):
            sel = h[col].astype(bool) & np.isfinite(h["m606"])
            if sel.sum():
                out[key] = float(np.mean(mass_from_absmag(h.loc[sel, "m606"] - dm, m_TO)))
    except (FileNotFoundError, ValueError):
        pass
    try:
        ga = pd.read_csv(os.path.join(I, f"{g}_gaia.csv.gz"), usecols=["phot_g_mean_mag", "p_mem"])
        sel = (ga["p_mem"] > 0.5) & np.isfinite(ga["phot_g_mean_mag"])
        out["gaia"] = float(np.mean(mass_from_absmag(ga.loc[sel, "phot_g_mean_mag"] - dm, m_TO)))
    except (FileNotFoundError, ValueError):
        pass
    try:
        lo = pd.read_csv(os.path.join(I, f"{g}_los.csv.gz"), usecols=["G", "mem"])
        sel = lo["mem"].astype(bool) & np.isfinite(lo["G"])
        out["los"] = float(np.mean(mass_from_absmag(lo.loc[sel, "G"] - dm, m_TO))) if sel.sum() else m_TO
    except (FileNotFoundError, ValueError):
        out["los"] = m_TO
    return out
