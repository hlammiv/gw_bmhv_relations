#!/bin/sh
# Track J4: subtracted two-loop mode rule.  Requires wolframscript; reuses calc/trackH/h_engine.wl (trG, wick1;
# wick2 only in the cross-checks j2 and "j3 check").  One process at a time, nice 19, 2 GB.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
ulimit -v 2000000
W="nice -n 19 wolframscript -file"
$W j1_nested_mode.wl   > j1_nested_mode.out 2>&1   # rule vs Paper II fermion counterterms (about 1 min)
$W j2_class_check.wl   > j2_class_check.out 2>&1   # cross-check: class-by-class exact values, massless engine (a few min)
$W j3_photon.wl check  > j3_photon_check.out 2>&1  # photon: defect identity (massless engine) + rule
grep -h "rule\|target\|Q_defect" j1_nested_mode.out j3_photon_check.out
