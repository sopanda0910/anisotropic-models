"""Run the whole Phase-D data pipeline (see docs/DATA.md) for one or more clusters.

Usage:  .venv/Scripts/python scripts/run_phase_d.py [NGC6752] [NGC104] [NGC6121 ...]
        .venv/Scripts/python scripts/run_phase_d.py --survey      (all of gcdata.SURVEY)
        .venv/Scripts/python scripts/run_phase_d.py --survey2     (gcdata.SURVEY2; --survey3, --ext)
Order: prepare_gaia -> prepare_los -> prepare_hst (if a HACKS catalogue exists)
       -> (prepare_crowded, 47 Tuc only) -> explore_kinematics.
47 Tuc takes ~10 min, NGC 6752 ~2 min. The survey figures are made afterwards by
scripts/survey_compare.py (docs/SURVEY.md).
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gcdata as g  # noqa: E402

names = g.survey_names(sys.argv[1:]) or ["NGC6752", "NGC104"]   # --survey, --survey2, --survey3, --ext
for name in names:
    p = g.cluster_params(name)
    steps = ["prepare_gaia.py", "prepare_los.py"]
    if os.path.isdir(os.path.join(g.RAW, "hst_hacks", p["hst_name"])):
        steps.append("prepare_hst.py")
    if p["name"] == "NGC_104":
        steps.append("prepare_crowded.py")
    steps.append("explore_kinematics.py")
    for s in steps:
        print(f"=== {name}: {s}", flush=True)
        subprocess.run([sys.executable, "-W", "ignore", os.path.join(HERE, s), name], check=True)
