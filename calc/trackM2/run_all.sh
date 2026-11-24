#!/bin/bash
# Track M2 (python/sympy only). About 5 minutes, < 1 GB.
cd "$(dirname "$0")"
python3 t0_integrals.py > t0_integrals.out 2>&1   # F2 engine: kite = 6 zeta3, IBP checks
python3 validate.py     > validate.out 2>&1       # triangle and two-loop vertex checks
python3 twoloop.py      > twoloop.out 2>&1        # two-loop AAA blob at (k,-k,0), khat != 0
python3 threeloop.py    > threeloop.out 2>&1      # three-loop Y^2 TrY^5 vertex
