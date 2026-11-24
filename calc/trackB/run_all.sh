#!/bin/bash
# Runs every track-B check from this directory. Usage: bash run_all.sh
cd "$(dirname "$0")" || exit 1
for s in check_operator_identities check_measure_lemma check_anomaly check_blocking_pv check_z5 check_wilson_tautology check_dprime check_tower_counterterms; do
  echo "===== $s"; python3 "$s.py" > "run_$s.log" 2>&1 && tail -1 "run_$s.log" || { echo "FAILED: see run_$s.log"; exit 1; }
done
