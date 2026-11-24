#!/bin/bash
# Track M5 (index F6, J7): gamma5-odd three-photon function at q != 0 by expansion by regions.
# One process, nice 19, ulimit -v 2 GB, FORM single-threaded with the small buffers of form_hdr.txt.
# FORM scratch and generated programs in fw/ (git-ignored); per-piece results cached in results/.
# About 25 min on an idle core (BMHV ~5 min, Kreimer ~15 min, sympy assembly ~10 min).
set -e
cd "$(dirname "$0")"
ulimit -v 2000000
export OMP_NUM_THREADS=1
P="nice -n 19 python3 -I"
$P regions.py          > regions.out 2>&1    # brute-force region enumeration, all orderings
$P run5.py run T       > run_T.log 2>&1      # one-loop triangle, regions H, S1
$P run5.py run KIN     > run_KIN.log 2>&1    # kinetic insertions
$P run5.py run D       > run_D.log 2>&1      # two-loop graphs, H, S1, S2, Feynman and gauge parts
$P assemble.py         > assemble.out 2>&1   # BMHV rows, Ktil(q) order by order
$P run5.py run KT      > run_KT.log 2>&1     # Kreimer one loop
$P run5.py run KD      > run_KD.log 2>&1     # Kreimer two loops
$P assembleK.py        > assembleK.out 2>&1  # Kreimer readings E1, E2, E3 and Bose average
$P poles.py          > poles.out 2>&1      # region-wise poles of P before division by G (BMHV all rows; Kreimer E2)
