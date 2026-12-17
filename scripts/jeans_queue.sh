#!/bin/bash
# Queue of Jeans profiles for the dark-mass tests (PLAN.md 2026-12-17), N at a time; a job whose output exists is
# skipped, so an interrupted queue resumes. Each line of the job list: <tag> <which> [ad]
# Usage: bash scripts/jeans_queue.sh [N=3]
export PYTHONPATH=. NUMBA_NUM_THREADS=2
N=${1:-3}
jobs_list() {
  for t in real; do for a in 10 30 100; do echo "$t mu_d $a"; done; done
  for f in data/interim/jeans_dark_0.012_*.npz; do t=$(basename $f .npz); t=${t#jeans_}; echo "$t mu"; echo "$t mu_d"; done
  for f in data/interim/jeans_dark_0.3_*.npz; do t=$(basename $f .npz); t=${t#jeans_}; echo "$t mu_d 30"; done
  for f in data/interim/jeans_fake_0.0_*.npz; do t=$(basename $f .npz); t=${t#jeans_}; echo "$t mu_d 30"; done
}
jobs_list | while read t w a; do
  out="data/interim/jeans_${t}_${w}${a:+_a$a}.json"
  [ -f "$out" ] && continue
  .venv/Scripts/python -u scripts/jeans_fit.py profile $t --which $w ${a:+--ad $a} > logs/jeans_profile_${w}${a:+_a$a}_$t.log 2>&1 &
  while [ $(jobs -r | wc -l) -ge $N ]; do sleep 2; done
done
wait
echo "queue done"
