#!/bin/sh
# refL3: independent referee check of Track L3 (ghost sector, S2 parts of the fermion vertex, abelian gluon part).
# Engine: eng/ = copy of calc/refL2b engine (independent of calc/trackL2, calc/trackL3). ~1 min, python3 + sympy.
cd "$(dirname "$0")"
python3 -I ghost.py     > /dev/null || exit 1
python3 -I fermion.py   > /dev/null || exit 1
python3 -I fvertexCA.py > /dev/null || exit 1
python3 -I analysis.py
