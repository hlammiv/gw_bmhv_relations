#!/bin/bash
# Track F3: theory-B zero-mode vertex at khat_e != 0. Each script exits non-zero on failure.
# Runtime about 75 min on 4 threads (c3 about 45 min, c4 about 15 min); peak memory under 1 GB.
cd "$(dirname "$0")"
fail=0
for s in c1_bruteforce c2_ward_checks c3_vertex_khat c4_mismatch; do
  OMP_NUM_THREADS=4 python -I -W ignore $s.py > $s.out 2>&1 || { echo "FAIL $s"; fail=1; }
done
exit $fail
