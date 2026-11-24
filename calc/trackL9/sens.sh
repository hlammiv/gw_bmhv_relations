#!/bin/bash
# L9 sensitivity runs for rho G c (two kinematics), cheap (~1 min each): BM's one-loop S2 GG counterterm with
#   _sw    : finite transverse 5/6 S2 Sbar_GG term set to 0 (L7_SW=1; the (1/3) gbar qbar^2 restoring term kept)
#   _nocte : evanescent singular (1/3ep) gbar qhat^2 part set to 0 (L7_NO_CTE=1)
# Wrap with the shared lock.  Then: python3 -I sens.py > sens.out
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
for k in RGC RGC2; do
  L7_SW=1 nice -n 19 python3 -I -u run.py $k B Q 2,c > run_${k}BQ_sw.out 2>&1 || { echo FAILED $k sw; exit 1; }
  L7_NO_CTE=1 nice -n 19 python3 -I -u run.py $k B Q 2,c > run_${k}BQ_nocte.out 2>&1 || { echo FAILED $k nocte; exit 1; }
  echo done $k
done
