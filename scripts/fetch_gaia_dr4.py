"""Download Gaia DR4 data around the target globular clusters.

Usage:  .venv/Scripts/python scripts/fetch_gaia_dr4.py [NGC104 NGC6752 ...]
        .venv/Scripts/python scripts/fetch_gaia_dr4.py --survey     (all of gcdata.SURVEY)
        .venv/Scripts/python scripts/fetch_gaia_dr4.py --survey2    (gcdata.SURVEY2; --survey3, --ext)

For each cluster this saves, under data/raw/gaia_dr4/:
  <name>_gaia_source.csv.gz       gaiadr4.gaia_source, sources with a proper motion,
                                  inside a cone of radius ~1.3 x tidal radius
                                  (so that the outskirts and the field population are sampled)
  <name>_crowded_field.csv.gz     gaiadr4.crowded_field_source for that region, if the
                                  cluster has a dedicated DR4 crowded-field reduction (47 Tuc does)

Cluster centres and tidal radii come from Baumgardt's combined_table.txt
(data/raw/baumgardt/). See PLAN.md, Phase D.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(__file__))
import gaia_tap  # noqa: E402
import gcdata as g  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "raw", "gaia_dr4")

# name: (ra_deg, dec_deg, cone radius in deg, crowded-field region name or None)
# Tidal radii from Baumgardt: 47 Tuc r_t = 124.6 pc at 4.52 kpc -> 1.58 deg;
# NGC 6752 r_t = 66.4 pc at 4.12 kpc -> 0.92 deg.
CLUSTERS = {
    "NGC104": (6.02379, -72.08131, 2.0, "NGC104"),
    "NGC6752": (287.71710, -59.98455, 1.2, None),
}
# Survey clusters (2026-12-04, docs/SURVEY.md): cone radius min(1.1 r_t, 1 deg) and, to keep
# the downloads manageable, G < 19.5 in the query (the kinematic sample uses G < 19).
SURVEY_GLIM = 19.5
SURVEY_RMAX = 1.0
MAX_ROWS_PER_QUERY = 1_500_000   # larger cones are split into declination strips


SOURCE_COLS = """source_id, ra, dec, ra_error, dec_error,
 parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
 ra_dec_corr, ra_pmra_corr, ra_pmdec_corr, dec_pmra_corr, dec_pmdec_corr,
 parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr,
 astrometric_params, astrometry_origin, ruwe, astrometric_excess_noise,
 astrometric_sigma5d_max, visibility_periods_used, ipd_frac_multi_peak,
 ipd_gof_harmonic_amplitude, unreliable_astrometry, blended, tentative_parallax_bias,
 phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, unreliable_g_photometry,
 phot_g_n_obs, g_photometry_origin, colour_origin,
 radial_velocity, radial_velocity_error, rv_nb_transits, rv_renormalised_gof,
 rv_single_outlier_probability, has_systemic_rv, rv_assumed_sb2, fraction_double_lined,
 rvs_spec_sig_to_noise, grvs_mag, radial_velocity_origin, phot_variable_flag,
 teff, logg, mh"""

CROWDED_COLS = """source_id, ra, dec, ra_error, dec_error, parallax, parallax_error,
 pmra, pmra_error, pmdec, pmdec_error, pmra_pmdec_corr, parallax_pmra_corr,
 parallax_pmdec_corr, astrometric_params, astro_pipeline, astrometric_excess_noise,
 astrometric_sigma5d_max, astrometric_gof_al, visibility_periods_used, is_spurious,
 matched, phot_g_mean_mag, phot_proc_mode, n_scans"""


# NGC 3201 (b = +8.6 deg): on 2026-12-04 every query on its 1-deg cone, even 1,000-row
# declination strips, was aborted by the archive's 60-s limit, while a single 0.6-deg cone
# worked. Use 0.6 deg = 0.6 r_t, the outer limit of the survey analysis anyway.
RMAX_OVERRIDE = {"NGC3201": 0.6}


def survey_cone(name):
    """(ra, dec, radius, None) of a survey cluster, in degrees: 1.1 tidal radii, capped at the survey limit."""
    p = g.cluster_params(name)
    rt_deg = p["rt_arcmin"] / 60.0
    rmax = RMAX_OVERRIDE.get(p["gaia_name"], SURVEY_RMAX)
    return p["ra0"], p["dec0"], round(min(1.1 * rt_deg, rmax), 3), None


def _count(where):
    """Server-side COUNT(*), cached in data/raw/gaia_dr4/_counts.json (slow when the archive is busy)."""
    import json
    import re
    tag = re.sub(r"[^0-9.-]+", "_", re.search(r"CIRCLE\(([^)]*)\)", where).group(1))
    cf = os.path.join(OUT, f"_counts_{tag}.json")   # one cache per cone (parallel fetches)
    cache = json.load(open(cf)) if os.path.exists(cf) else {}
    if where not in cache:
        cache[where] = int(gaia_tap.async_query(f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source {where}",
                                                verbose=False)["n"][0])
        json.dump(cache, open(cf, "w"), indent=0)
    return cache[where]


def _strip_where(ra, dec, rad, d0, d1, glim):
    return (f"WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{rad})) AND pmra IS NOT NULL "
            f"AND phot_g_mean_mag < {glim} AND dec >= {d0:.6f} AND dec < {d1:.6f}")


def _get_strip(name, ra, dec, rad, d0, d1, glim, depth=0):
    """Rows of one declination strip of the cone, checked against its COUNT(*). If the COUNT
    or the download is aborted (the archive stops anonymous jobs after 60 s when busy) or the
    strip is too large, it is split in two and each half is fetched the same way.
    (Annuli built with 0=CONTAINS(...) and magnitude slices were tried first: both scan the
    whole cone and time out.) Returns a list of DataFrames."""
    w = _strip_where(ra, dec, rad, d0, d1, glim)
    n = None
    try:
        n = _count(w)
    except RuntimeError as e:
        print(f"[{name}]  count dec {d0:.3f}..{d1:.3f} failed ({str(e)[:40]}...)", flush=True)
    if n is not None and n <= MAX_ROWS_PER_QUERY:
        for attempt in range(2):
            try:
                d = gaia_tap.async_query(f"SELECT {SOURCE_COLS} FROM gaiadr4.gaia_source {w}",
                                         poll=10, timeout=4 * 3600, expected=n, verbose=False)
                print(f"[{name}]  got {len(d)} rows for dec {d0:.3f}..{d1:.3f}", flush=True)
                return [d]
            except RuntimeError as e:
                print(f"[{name}]  download dec {d0:.3f}..{d1:.3f} (n={n}) failed: {str(e)[:60]}", flush=True)
    if depth > 10:
        raise RuntimeError(f"[{name}] cannot fetch strip {d0}-{d1}")
    dm = 0.5 * (d0 + d1)
    return (_get_strip(name, ra, dec, rad, d0, dm, glim, depth + 1) +
            _get_strip(name, ra, dec, rad, dm, d1, glim, depth + 1))


def fetch_split(name, ra, dec, rad, glim, f1, n_strips=1):
    """Download a cone (G < glim) as declination strips, each checked against its COUNT(*)."""
    import numpy as np
    import pandas as pd
    edges = np.linspace(dec - rad - 1e-4, dec + rad + 1e-4, n_strips + 1)
    parts = []
    for d0, d1 in zip(edges[:-1], edges[1:]):
        parts += _get_strip(name, ra, dec, rad, d0, d1, glim)
    df = pd.concat(parts, ignore_index=True)
    if df["source_id"].duplicated().any():
        raise RuntimeError(f"[{name}] duplicate source_ids")
    df.to_csv(f1, index=False, compression="gzip")
    print(f"[{name}] {len(df)} rows -> {f1}", flush=True)


def fetch(name):
    """Download the Gaia DR4 data of one cluster; files that already exist are kept.

    Clusters listed in CLUSTERS get the full-depth cone (and their crowded-field table); all others get
    the survey cone with the bright magnitude limit, split into strips when it is large.
    """
    name = g.cluster_params(name)["gaia_name"]
    os.makedirs(OUT, exist_ok=True)
    f1 = os.path.join(OUT, f"{name}_gaia_source.csv.gz")
    if name not in CLUSTERS:
        ra, dec, rad, region = survey_cone(name)
        if not os.path.exists(f1):
            fetch_split(name, ra, dec, rad, SURVEY_GLIM, f1, n_strips=1 if rad < 0.9 else 8)
        else:
            print(f"[{name}] exists: {f1}")
        return
    ra, dec, rad, region = CLUSTERS[name]

    if not os.path.exists(f1):
        print(f"[{name}] gaia_source cone r={rad} deg ...", flush=True)
        t0 = time.time()
        where = (f"WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{rad})) AND pmra IS NOT NULL")
        n = int(gaia_tap.async_query(f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source {where}",
                                     verbose=False)["n"][0])
        print(f"[{name}] expecting {n} rows", flush=True)
        df = gaia_tap.async_query(f"SELECT {SOURCE_COLS} FROM gaiadr4.gaia_source {where}",
                                  poll=15, timeout=4 * 3600, expected=n)
        df.to_csv(f1, index=False, compression="gzip")
        print(f"[{name}] {len(df)} rows -> {f1} ({time.time()-t0:.0f}s)", flush=True)
    else:
        print(f"[{name}] exists: {f1}")

    if region:
        f2 = os.path.join(OUT, f"{name}_crowded_field.csv.gz")
        if not os.path.exists(f2):
            print(f"[{name}] crowded_field_source region={region} ...", flush=True)
            where = f"WHERE region_name = '{region}'"
            n = int(gaia_tap.async_query(f"SELECT COUNT(*) AS n FROM gaiadr4.crowded_field_source {where}",
                                         verbose=False)["n"][0])
            print(f"[{name}] expecting {n} rows", flush=True)
            df = gaia_tap.async_query(f"SELECT {CROWDED_COLS} FROM gaiadr4.crowded_field_source {where}",
                                      poll=15, timeout=4 * 3600, expected=n)
            df.to_csv(f2, index=False, compression="gzip")
            print(f"[{name}] {len(df)} rows -> {f2}", flush=True)
        else:
            print(f"[{name}] exists: {f2}")


if __name__ == "__main__":
    # --survey: the original 15; --survey2 / --survey3 / --ext: extension (docs/DATA.md section 16)
    names = g.survey_names(sys.argv[1:]) or ["NGC6752", "NGC104"]
    for n in names:
        fetch(n)
