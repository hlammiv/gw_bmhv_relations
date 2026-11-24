#!/bin/bash
# Referee 3: run every check (each exits non-zero on failure).  r1 needs ~1 GB and a few minutes.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
fail=0
python3 -u r1_T1_grid.py > r1_T1_grid.out 2>&1 || fail=1
python3 r2a_xi_mp.py > r2a_xi_mp.out 2>&1 || fail=1
for s in A B C D E F; do python3 r2b_folded.py $s > r2b_$s.out 2>&1 || fail=1; done
python3 r2c_gridcheck.py > r2c_gridcheck.out 2>&1 || fail=1
python3 r2d_bare_nontransverse.py > r2d_bare_nontransverse.out 2>&1 || fail=1
python3 r3_bmhv_YL.py > r3_bmhv_YL.out 2>&1 || fail=1
tail -n1 r1_T1_grid.out r2a_xi_mp.out r2b_?.out r3_bmhv_YL.out
exit $fail
