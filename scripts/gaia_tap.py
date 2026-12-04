"""Minimal Gaia archive TAP client (plain HTTP + pandas; avoids astropy, which is
blocked by Windows Smart App Control on this machine)."""
import io, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
import pandas as pd

BASE = "https://gea.esac.esa.int/tap-server/tap"

def _post(url, params, timeout=300):
    data = urllib.parse.urlencode(params).encode()
    return urllib.request.urlopen(url, data, timeout=timeout)

def sync(adql, timeout=300):
    """Synchronous query (small results, < ~2000-3000 rows by default limit)."""
    r = _post(BASE + "/sync", {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout)
    return pd.read_csv(io.BytesIO(r.read()))

def async_query(adql, poll=5, timeout=3600, verbose=True, maxrec=20_000_000, expected=None):
    """Asynchronous query for large results. Returns a DataFrame.

    The service silently truncates results at a default MAXREC (50,000 rows observed for
    DR4 on 2026-12-04), so we always pass an explicit MAXREC and, if `expected` (row count
    from a COUNT(*) query) is given, check that nothing was dropped."""
    r = _post(BASE + "/async", {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                "PHASE": "RUN", "MAXREC": str(maxrec), "QUERY": adql})
    job = r.geturl()  # redirected to the job URL
    t0 = time.time()
    while True:
        phase = urllib.request.urlopen(job + "/phase", timeout=60).read().decode().strip()
        if verbose:
            print(f"  [{time.time()-t0:6.0f}s] {phase}", flush=True)
        if phase in ("COMPLETED", "ERROR", "ABORTED"):
            break
        if time.time() - t0 > timeout:
            raise TimeoutError(job)
        time.sleep(poll)
    if phase != "COMPLETED":
        err = urllib.request.urlopen(job + "/error", timeout=60).read().decode(errors="replace")
        raise RuntimeError(f"{phase}: {err[:2000]}")
    res = urllib.request.urlopen(job + "/results/result", timeout=timeout).read()
    df = pd.read_csv(io.BytesIO(res))
    if expected is not None and len(df) != expected:
        raise RuntimeError(f"truncated result: got {len(df)} rows, expected {expected}")
    if len(df) in (2000, 3000, 50000, maxrec):
        print(f"  WARNING: {len(df)} rows is a typical TAP row cap -- check for truncation")
    return df

def columns(table):
    return sync(f"SELECT column_name, datatype, unit, description FROM tap_schema.columns "
                f"WHERE table_name = '{table}'")
