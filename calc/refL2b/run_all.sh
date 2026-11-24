#!/bin/sh
# refL2b: independent two-loop two-point check (gluon C_A S_2, fermion C2^2 and C2 C_A), general xi, BMHV and NDR.
# Pure python3 (sympy only; no python-flint, nothing imported from calc/trackL2 or calc/refL2). ~30 s, < 300 MB.
cd "$(dirname "$0")"
rm -f avg_cache.pkl
python3 -I fermion2.py > fermion2.out 2>&1 || exit 1
python3 -I gluon2.py   > gluon2.out   2>&1 || exit 1
python3 -I analysis.py > /dev/null    2>&1 || exit 1
grep -c CONFIRMED analysis.out; grep DISAGREES analysis.out || echo "no disagreements"
