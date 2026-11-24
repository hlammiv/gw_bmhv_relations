#!/bin/bash
# Track M4 (Kreimer test).  Single process, nice 19, ulimit -v 2 GB, FORM single-threaded
# (buffer sizes in form_hdr.txt keep FORM+Forcer below 2 GB of address space).  About 10 min.
set -e
cd "$(dirname "$0")"
ulimit -v 2000000
export OMP_NUM_THREADS=1
P="nice -n 19 python3 -I"
$P kreimer_forests.py > kreimer_forests.out 2>&1   # (a) forests of the full three-loop graphs vs trackM3 sOut rule
$P local_terms.py     > local_terms.out 2>&1       # (c) no Bose-symmetric local eps-term; no symmetric fermion CT
$P vertex_form.py run 1 > run_L1.log 2>&1         # (b) two-loop vertex graphs (calibration), FORM+Forcer, D-dim eps
$P vertex_form.py run 2 > run_L2.log 2>&1         # (b) 48 three-loop vertex graph files (24 orderings x F,G)
$P combine.py         > combine.out 2>&1           # (b) prescriptions, calibration, table
$P bk_slots.py        > bk_slots.out 2>&1          # referee: single cut points at e1,e2,A,B,e3; Bezuglov-Kniehl internal averages
$P uniform.py         > uniform.out 2>&1           # referee: uniform average over all 10 cut points (2012.05918 convention)
