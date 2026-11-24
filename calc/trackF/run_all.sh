#!/bin/bash
# Track F: run every check; each script asserts and exits non-zero on failure.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
fail=0
for f in f1_hedgehog_integer f2_bubble_integer f3_radial_continuation f4_local_propagator f5_cone f6_weights_orientation f7_ball g1_bulk_photon_integrand g3_modulus_regulator g2_selfenergy_vertex h1_loop_traces h2_vacpol_folded; do
  python3 -W ignore $f.py > $f.out 2>&1; rc=$?
  echo "$f: exit $rc ($(tail -1 $f.out))"
  [ $rc -ne 0 ] && fail=1
done
exit $fail
