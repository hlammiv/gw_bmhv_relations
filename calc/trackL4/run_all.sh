#!/bin/sh
# Track L4: C2^2, C2 C_A, C_A^2 parts of the two-loop fermion kinetic counterterm K, and the two-loop Rbar c psi function.
# Single process each, foreground, < 300 MB.  python with python-flint, sympy, numpy (user site-packages are added
# inside the scripts, so `python -I` works).  Uses the engine of calc/trackL2 and helpers of calc/trackL3/ghostsector.py.
# fvertex4.py about 1.6 h (5735 s), rcpsi.py about 25 min (1401 s), analysis4.py seconds.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
for f in fvertex4 rcpsi analysis4; do
  echo "== $f"; nice -n 10 python3 -I $f.py > $f.out 2>&1; tail -4 $f.out
done
