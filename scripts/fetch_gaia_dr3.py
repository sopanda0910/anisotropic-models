"""Download Gaia DR3 (= EDR3 astrometry) around 47 Tuc for the DR3-vs-DR4 comparison.

Usage:  .venv/Scripts/python scripts/fetch_gaia_dr3.py [radius_arcmin]

Saves, under data/raw/gaia_dr3/:
  NGC104_gaia_dr3.csv.gz           gaiadr3.gaia_source, pmra not null, cone of radius
                                   `radius_arcmin` (default 16.5', enough to cover the DR4
                                   profile bins out to 15.97') about the Baumgardt centre.
                                   DR3 astrometric reference epoch is J2016.0.
  NGC104_dr3_neighbourhood.csv.gz  gaiadr4.dr3_neighbourhood rows for every DR4
                                   gaia_source in the same cone (the official DR4 <-> DR3
                                   source association: source_id, dr3_source_id,
                                   magnitude_difference, angular_distance [mas],
                                   proper_motion_propagation, probable_match).

The Gaia TAP server silently truncates large results, so a COUNT(*) is run first and
the row count is checked (gaia_tap.async_query(..., expected=n)).
See scripts/compare_edr3_dr4.py and docs/DATA.md section 15.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(__file__))
import gaia_tap  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "raw", "gaia_dr3")
RA0, DEC0 = 6.02379, -72.08131

DR3_COLS = """source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,
 phot_g_mean_mag, ruwe, astrometric_excess_noise, ipd_frac_multi_peak,
 ipd_gof_harmonic_amplitude, visibility_periods_used, astrometric_params_solved, ref_epoch"""


def run_counted(select, where, out, label):
    """Run one archive query after first asking how many rows it should return, so that a truncated
    download is noticed. Skipped if the output file already exists.
    """
    if os.path.exists(out):
        print(f"exists: {out}")
        return
    n = int(gaia_tap.async_query(f"SELECT COUNT(*) AS n {where}", verbose=False)["n"][0])
    print(f"{label}: expecting {n} rows", flush=True)
    t0 = time.time()
    df = gaia_tap.async_query(f"SELECT {select} {where}", poll=10, timeout=3 * 3600, expected=n)
    df.to_csv(out, index=False, compression="gzip")
    print(f"{label}: {len(df)} rows -> {out} ({time.time() - t0:.0f}s)", flush=True)


def main(radius_arcmin=16.5):
    """Download the DR3 sources of 47 Tuc within radius_arcmin, then the DR3-DR4 neighbourhood table."""
    os.makedirs(OUT, exist_ok=True)
    rad = radius_arcmin / 60.0
    cone = f"1=CONTAINS(POINT(ra,dec),CIRCLE({RA0},{DEC0},{rad}))"
    run_counted(DR3_COLS, f"FROM gaiadr3.gaia_source WHERE {cone} AND pmra IS NOT NULL",
                os.path.join(OUT, "NGC104_gaia_dr3.csv.gz"), "DR3 gaia_source")
    # The JOIN of dr3_neighbourhood with a gaia_source cone times out on the server, so
    # select by source_id range instead: the top bits of a Gaia source_id are the HEALPix
    # level-12 index (source_id >> 35), so the DR4 ids in the cone span a compact range.
    # The range is a superset of the cone; rows are trimmed to DR4 sources in the cone.
    out = os.path.join(OUT, "NGC104_dr3_neighbourhood.csv.gz")
    if os.path.exists(out):
        print(f"exists: {out}")
        return
    import numpy as np
    import pandas as pd
    sys.path.insert(0, os.path.dirname(__file__))
    import gcdata
    d4 = pd.read_csv(os.path.join(ROOT, "data", "raw", "gaia_dr4", "NGC104_gaia_source.csv.gz"),
                     usecols=["source_id", "ra", "dec"])
    x, y = gcdata.sky_to_xy(d4.ra.values, d4.dec.values, RA0, DEC0)
    ids = d4.source_id.values[np.hypot(x, y) * 60 < radius_arcmin]
    lo, hi = (int(ids.min()) >> 35) << 35, ((int(ids.max()) >> 35) + 1) << 35
    tmp = out + ".tmp.csv.gz"
    run_counted("source_id, dr3_source_id, magnitude_difference, angular_distance, "
                "proper_motion_propagation, probable_match",
                f"FROM gaiadr4.dr3_neighbourhood WHERE source_id BETWEEN {lo} AND {hi}",
                tmp, "DR4 dr3_neighbourhood (id range)")
    nb = pd.read_csv(tmp)
    nb = nb[np.isin(nb.source_id.values, ids)]
    nb.to_csv(out, index=False, compression="gzip")
    os.remove(tmp)
    print(f"dr3_neighbourhood: {len(nb)} rows for DR4 sources in the cone -> {out}")


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 16.5)
