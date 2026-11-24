#!/bin/sh
# Track H: reruns all checks. Requires wolframscript (no packages). h1-h4, h6: about a minute; h5 (general xi): several minutes.
cd "$(dirname "$0")"
for f in h1_photon2loop h2_fermion2loop h3_fermion_selfenergy h4_gamma5odd_triangle h6_fourphoton h5_general_xi; do
  echo "== $f"; wolframscript -file $f.wl > $f.out 2>&1; cat $f.out
done
