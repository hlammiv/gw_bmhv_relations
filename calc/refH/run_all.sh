#!/bin/sh
# Referee code for Track H (independent of calc/trackH). Requires wolframscript; under a minute in total.
cd "$(dirname "$0")"
for f in r0_tests r1_validation r2_photon_bmhv r3_fermion_vertex r4_triangle r5_xi_oneloop; do
  echo "== $f"; wolframscript -file $f.wl > $f.out 2>&1; cat $f.out
done
