#!/bin/bash
# Track F5: the Khat = 0 odd sector of theory B.  Each script asserts and exits non-zero on failure.
# Single process, one thread, memory-capped; total runtime about 10 min, peak memory about 1.5 GB (p1, n = 2 matrices).
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
fail=0
for s in s0_derive p1_transverse p2_limits p3_fieldlevel; do
  bash -c "ulimit -v 2500000; nice -n 10 python3 -I -u -W ignore $s.py" > $s.out 2>&1 || { echo "FAIL $s"; fail=1; }
done
[ $fail = 0 ] && echo "all passed"
exit $fail
