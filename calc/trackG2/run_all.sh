#!/bin/sh
# Track G2 (J12): run every check. Each script exits non-zero if an assertion fails.
# h2 with grids 24 32 48 takes ~15 min (numbers in trackG_nogo.tex; output kept in h2_selfenergy_cut.out);
# default grids (16 24) take ~1 min.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
for s in h1_locality.py h3_gw.py h2_selfenergy_cut.py; do
  echo "=== $s"; python3 -I "$s"
done
