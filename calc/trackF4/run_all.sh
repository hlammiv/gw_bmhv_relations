#!/bin/bash
# Track F4: gamma5-odd sector of theory B, one loop, abelian. Each script asserts and exits non-zero on failure.
# Single process, one thread, memory-capped; total runtime about 2 min, peak memory under 1 GB (o1, n = 2 matrices).
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
fail=0
for s in o1_supertrace o2_triangle_onebulk o3_species_fold; do
  bash -c "ulimit -v 2500000; nice -n 10 python3 -I -W ignore $s.py" > $s.out 2>&1 || { echo "FAIL $s"; fail=1; }
done
[ $fail = 0 ] && echo "all passed"
exit $fail
