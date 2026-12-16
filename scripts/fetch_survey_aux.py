"""Download the non-Gaia inputs for the survey clusters (docs/SURVEY.md).

Usage:  .venv/Scripts/python scripts/fetch_survey_aux.py [NGC6121 ...]     (default: gcdata.SURVEY)
        .venv/Scripts/python scripts/fetch_survey_aux.py --survey2 | --survey3 | --ext

For each cluster, if not already present:
  data/raw/baumgardt/<ngcNNN>.txt         Baumgardt per-star RV compilation
        https://people.smp.uq.edu.au/HolgerBaumgardt/globular/appendix/<ngcNNN>.txt
  data/raw/hst_hacks/<ngcNNNN>_vdisp.txt  Libralato+22 binned dispersions
  data/raw/hst_hacks/<ngcNNNN>/...        HACKS bundle, but only the PM catalogue and the
                                          ACS/WFC F606W and F814W photometric catalogues (.txt)
        https://archive.stsci.edu/hlsps/hacks/bundles/hlsp_hacks_hst_multi_<ngcNNNN>_multi_v1.0_phot-pm-catalog-bundle.tar.gz
The bundle is streamed to a temporary file, the needed members are extracted with the
tarfile 'data' filter (no links, no absolute paths), and the bundle is deleted.
HACKS has no catalogue for NGC 5139 (omega Cen) or NGC 4372; they get no HST data here.
Note: on this machine archive.stsci.edu is reachable from PowerShell-launched processes
but not from the Git-Bash sandbox.
"""
import os
import re
import shutil
import sys
import tarfile
import urllib.request

sys.path.insert(0, os.path.dirname(__file__))
import gcdata as g  # noqa: E402

BM_URL = "https://people.smp.uq.edu.au/HolgerBaumgardt/globular/appendix/{}.txt"
HACKS = "https://archive.stsci.edu/hlsps/hacks"
BUNDLE = HACKS + "/bundles/hlsp_hacks_hst_multi_{0}_multi_v1.0_phot-pm-catalog-bundle.tar.gz"
VDISP = HACKS + "/velocity_dispersions/hlsp_hacks_hst_acs-wfc3_{0}_multi_v1.0_vdisp.txt"
# not in HACKS (bundle index checked 2026-12-04): omega Cen, NGC 4372 (both URLs give 404)
NO_HACKS = {"ngc5139", "ngc4372"}
KEEP = re.compile(r"(pm-catalog\.txt$|acs-wfc_ngc\d{4}_f(606|814)w_v1\.0_phot-catalog-ep\d+\.txt$)")


def get(url, path, timeout=600):
    """Download url to path through a temporary ".part" file, so an interrupted download leaves no half file."""
    tmp = path + ".part"
    with urllib.request.urlopen(url, timeout=timeout) as r, open(tmp, "wb") as fh:
        shutil.copyfileobj(r, fh, 1 << 20)
    os.replace(tmp, path)


def fetch(name):
    """Download the auxiliary data of one cluster: Baumgardt's velocities, and the HST (HACKS) published
    dispersions and catalogue bundle, from which only the files matching KEEP are unpacked.
    """
    p = g.cluster_params(name)
    bm = os.path.join(g.RAW, "baumgardt", p["bm_name"] + ".txt")
    if not os.path.exists(bm):
        print(f"[{name}] Baumgardt RVs", flush=True)
        get(BM_URL.format(p["bm_name"]), bm)
    h = p["hst_name"]
    if h in NO_HACKS:
        print(f"[{name}] no HACKS catalogue")
        return
    vd = os.path.join(g.RAW, "hst_hacks", f"{h}_vdisp.txt")
    if not os.path.exists(vd):
        get(VDISP.format(h), vd)
    d = os.path.join(g.RAW, "hst_hacks", h)
    if os.path.isdir(d) and any(os.scandir(d)):
        print(f"[{name}] HACKS exists: {d}")
        return
    tgz = os.path.join(g.RAW, "hst_hacks", f"{h}_bundle.tar.gz")
    print(f"[{name}] HACKS bundle ...", flush=True)
    get(BUNDLE.format(h), tgz, timeout=3600)
    os.makedirs(d, exist_ok=True)
    with tarfile.open(tgz) as tf:
        mem = [m for m in tf.getmembers() if m.isfile() and KEEP.search(m.name)]
        tf.extractall(d, members=mem, filter="data")
    print(f"[{name}] extracted {len(mem)} files: {[os.path.basename(m.name) for m in mem]}", flush=True)
    os.remove(tgz)


if __name__ == "__main__":
    names = g.survey_names(sys.argv[1:]) or [n for n in g.SURVEY if n not in ("NGC104", "NGC6752")]
    for n in names:
        try:
            fetch(n)
        except Exception as e:  # keep going; report at the end
            print(f"[{n}] FAILED: {e!r}", flush=True)
