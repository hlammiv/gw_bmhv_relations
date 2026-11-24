#!/bin/sh
# Track G: run every check. Each script exits non-zero if an assertion fails.
# g3 with the default grids (16 24 32) takes a few minutes; the numbers quoted in trackG.tex are from
#   python3 g3_selfenergy_4d.py 24 32 48   (output kept in g3_selfenergy_4d.out).
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
for s in g1_free_2d.py g2_gauge_2d.py g4_sterile_shift.py g5_bmhv_grading.py g3_selfenergy_4d.py; do
  echo "=== $s"; python3 "$s"
done
