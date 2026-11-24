#!/bin/sh
# Track C: run every check (about 4 minutes in total). Each script asserts its claims and labels
# them as [TEST] (carries weight), [identity] (true by algebra) or [QED identity].
cd "$(dirname "$0")"
set -e
for s in c01_photon_selfenergy.py c02_four_photon.py c03_fermion.py c04_triangle_full.py \
         c05_operator_identities.py c06_newD_algebra.py c07_newD_oneloop.py; do
  echo "=== $s"; python3 "$s"
done
