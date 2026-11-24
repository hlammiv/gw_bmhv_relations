#!/bin/sh
# Referee code for Track L (independent of calc/trackL; uses the referee engine calc/refH/ref_engine.wl). About 15 s in total, < 0.5 GB.
cd "$(dirname "$0")"
for f in g1_gluon g2_fermion g3_xcheck g4_ghost g5_extras; do
  echo "== $f"; wolframscript -file $f.wl > $f.out 2>&1; cat $f.out
done
