#!/usr/bin/env bash
# Calibration of the dark-matter limit inside 15' (THEORY §24.2): profiles in mu_d (Plummer scale 10') of the fakes
# cut at R < 15' (scripts/jeans_cut.py): 11 without dark matter, 5 with 20% of M* at 10'. N jobs at a time; data sets
# whose output exists are skipped. Usage: bash scripts/jeans_queue_r15.sh [N]
N=${1:-3}
cd "$(dirname "$0")/.."
export PYTHONPATH=.
for f in data/interim/jeans_dark_0.2_10.0_*_r15.npz data/interim/jeans_fake_0.0_*_r15.npz; do
  t=$(basename "$f" .npz); t=${t#jeans_}
  [ -f "data/interim/jeans_${t}_mu_d_a10.json" ] && continue
  while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 5; done
  .venv/Scripts/python -u scripts/jeans_fit.py profile "$t" --which mu_d --ad 10 > "logs/jeans_profile_mu_d_a10_${t}.log" 2>&1 &
done
wait
echo "queue r15 done"
