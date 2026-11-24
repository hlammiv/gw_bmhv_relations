#!/bin/bash
# refF4: referee recomputation for trackF_fermion.tex. Foreground, < 1 GB. ~15 min.
cd "$(dirname "$0")"
for s in r1_sigma00 r2_KF r3_sym r3_a2_gauge r4_vertex_offforward r5_bruteforce_level r6_a1_a2_closed r6b_a1_gauge; do
  python -W ignore $s.py > $s.out 2>&1 || echo "FAIL $s"
done
