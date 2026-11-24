#!/bin/sh
# Track L: reruns all checks in the foreground (a few minutes). Requires wolframscript, no packages.
cd "$(dirname "$0")"
for f in l1_gluon_S2 l2_fermion_SE l3_oneloop_conversion; do
  echo "== $f"; wolframscript -file $f.wl > $f.out 2>&1; cat $f.out
done
