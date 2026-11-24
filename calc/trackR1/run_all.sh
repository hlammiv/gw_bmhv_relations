#!/bin/sh
# Track R1 (R-locality hierarchy). Each script asserts and exits non-zero on failure; outputs in *.out.
# Run under the shared lock (see notes): r1 ~1 min (FFTs, L=4096 2D, L=64 4D, < 1.5 GB), r2 ~1 min, r3 ~20 s, r4 ~15 min (dense L<=36), r5 (fixed-size Q=0 dipole, L<=384, CG) see r5 header.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
for s in r1_free_decay r2_bmhv_and_Og r3_gauged_lattice r4_classes_2d r5_dipole_volume; do
  echo "=== $s"; python3 -I "$s.py" > "$s.out" 2>&1 || { tail -20 "$s.out"; exit 1; }
  grep -E "FAIL|ALL CHECKS" "$s.out"
done
