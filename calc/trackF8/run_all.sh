#!/bin/bash
# Track F8: theory-B gamma5-even sector at two loops (derivation/trackF/trackF_twoloop_even.tex).
# Each script exits non-zero on failure.  One thread, memory-capped (< 2 GB).  No FORM is used (no fw/ scratch).
# Runtimes (one core): s1 ~10 s, s2 ~3 min, s3 ~30 min.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
fail=0
run() { bash -c "ulimit -v 2000000; nice -n 19 python3 -I -u -W ignore $1" > "${1%.py}.out" 2>&1 || { echo "FAIL $1"; fail=1; }; }
run s1_split.py
run s2_even_weights.py
run s3_domega_vp.py
[ $fail = 0 ] && echo "all passed"
exit $fail
