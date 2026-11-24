#!/bin/bash
# Referee J6e. Own engine eng.py; no worker module imported.  a_loops.py ~10 min, rest seconds.
set -e
cd "$(dirname "$0")"
python3 -I a_ksw.py   > a_ksw.out      # tree + KSW counterterms, broken phase (transcribed by the referee)
python3 -I -u a_loops.py > a_loops.out # fermion loops BMHV - NDR, top only
python3 -I a_compare.py > a_compare.out
python3 -I b_box.py   > b_box.out      # W-gamma box, DR-IR, general (c, xi_A, tau, a)
python3 -I c_vertex.py > c_vertex.out  # photon vertex+self-energy block, assembly of R_DR
