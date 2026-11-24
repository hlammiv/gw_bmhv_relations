#!/bin/sh
# Track J4c: automatic grouping rule for the subtracted two-loop mode rule (B9/J4 remainder).
# One locked job (shared lock, nice 19, 2 GB, 1 thread).  About 25 min in total (g4 about 18 min).
#   g1  abelian fermion Ward violation (Paper II Y^4, Y^2 TrY^2), all groups generated automatically
#   g2  photon two-point function N (Paper II), same machinery, closed-loop defect sites
#   g3  new case: non-abelian C_F C_A fermion Ward violation (spectator U(1)_R current), rule; exports g3_export.m
#   g4  direct massless two-loop check of the g3 groups with the calc/trackH engine (wolframscript)
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
flock $LOCK timeout 3600 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1
python3 -I g1_abelian_fermion.py > g1_abelian_fermion.out 2>&1
python3 -I g2_photon.py > g2_photon.out 2>&1
python3 -I g3_nonabelian.py > g3_nonabelian.out 2>&1
wolframscript -file g4_direct.wl > g4_direct.out 2>&1
'
grep -h "target - rule\|difference\|TOTAL\|direct - rule\|sum of new" g1_abelian_fermion.out g2_photon.out g3_nonabelian.out g4_direct.out
