#!/bin/sh
# Referee M7 (J7): independent recomputation. python3 (numpy, sympy) + FORM 4.3.1 + Forcer. One process, < 2 GB.
# main point (p1,p2,p3) = (-p,p,0); REFM7_KIN=cyc: cyclic image (0,-p,p) (Bose-symmetry / routing check).
# ~25 min per point (rgen ~5 min, rint ~7 min prep + 1 min Forcer + 4-10 min assembly).
cd "$(dirname "$0")"
python3 -I havg.py
python3 -u -I rgen.py > rgen_main.out 2>&1 && python3 -u -I rint.py > rint_main.out 2>&1
REFM7_KIN=cyc python3 -u -I rgen.py > rgen_cyc.out 2>&1 && REFM7_KIN=cyc python3 -u -I rint.py > rint_cyc.out 2>&1
