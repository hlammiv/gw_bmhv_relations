#!/bin/bash
# Track F7: two-loop Tr Y^5 (gamma5-odd three-photon) function of theory B.  Each script exits non-zero on failure.
# One thread, memory-capped (< 1 GB each).  FORM traces (gen_form.py, ~10 s) are cached in results/.
# Runtimes (one core): w1 ~1 min, t1 ~10 s, t2 ~50 min (orders 3 and 5).
# t3 (beyond |K| ~ 2) and t4 are WITHDRAWN after referee refF9: the Duffy rule does not resolve the soft-fermion
# layer at large |K|; their numbers are quadrature artefacts.  The large-K tail test is calc/refF9/r4_tail.py
# (layer-resolving rule).  t3/t4 are kept for the record and not run here.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
fail=0
run() { bash -c "ulimit -v 2000000; nice -n 19 python3 -I -u -W ignore $*" > "${1%.py}.out" 2>&1 || { echo "FAIL $1"; fail=1; }; }
python3 -I gen_form.py > gen_form.out 2>&1 || { echo "FAIL gen_form"; exit 1; }
run w1_transverse.py
run t1_triangle.py
run t2_ward.py 3 5
[ $fail = 0 ] && echo "all passed"
exit $fail
