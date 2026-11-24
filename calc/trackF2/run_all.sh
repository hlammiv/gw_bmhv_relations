#!/bin/bash
# Track F2 (fermion sector of the defect regulator). Each script exits non-zero on failure. ~30 min total, < 2.1 GB.
cd "$(dirname "$0")"
fail=0
for s in b1_integrand_bruteforce b2_sigma00 b3_level_mixing b4_mismatch_and_brane; do
  OMP_NUM_THREADS=2 python -W ignore $s.py > $s.out 2>&1 || { echo "FAIL $s"; fail=1; }
done
exit $fail
