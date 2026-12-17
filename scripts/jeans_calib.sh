#!/bin/bash
# Black-hole profiles of M4 and of every prepared fake cluster (data/interim/jeans_fake_*.npz), N at a time.
# The fakes themselves are drawn once by scripts/jeans_prep.py (see PLAN.md 2026-12-17).
# Usage: bash scripts/jeans_calib.sh [N=5] [which=mu]   (first-round results without the cusp: data/interim/jeans_v1/)
export PYTHONPATH=. NUMBA_NUM_THREADS=3
N=${1:-5}; W=${2:-mu}
tags="real $(ls data/interim/jeans_fake_*.npz | sed 's#.*/jeans_\(.*\)\.npz#\1#')"
for t in $tags; do
  [ -f data/interim/jeans_${t}_${W}.json ] && continue   # already done: lets an interrupted batch resume
  .venv/Scripts/python -u scripts/jeans_fit.py profile $t --which $W > logs/jeans_profile_${W}_$t.log 2>&1 &
  while [ $(jobs -r | wc -l) -ge $N ]; do sleep 2; done
done
wait
echo "profiles done"
