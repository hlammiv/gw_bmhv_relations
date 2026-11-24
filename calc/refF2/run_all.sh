#!/bin/bash
# Referee F2: independent checks of the bulk-photon section of Track F. Each script exits non-zero on failure.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
fail=0
for f in r1_formfactors r2_integrals r3_loop_traces; do
  python3 -W ignore $f.py > $f.out 2>&1; rc=$?
  echo "$f: exit $rc ($(tail -1 $f.out))"; [ $rc -ne 0 ] && fail=1
done
exit $fail
