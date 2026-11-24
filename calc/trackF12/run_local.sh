#!/bin/bash
# Track F12 (J1c): the cheap/medium second-code runs, done on the desktop.  Each run takes the shared batch lock,
# one thread, nice 19, 2 GB cap, and waits while available memory is below 3000 MB.
# The heavy runs (Z4 with both codes, Y4, ray B1, Z4 spectators) ran on lenore: see run_lenore.sh.
cd "$(dirname "$0")"
LOCK=${F12_LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock}
run() {   # run OUTFILE script args...
  out=$1; shift
  while [ "$(free -m | awk '/^Mem:/{print $7}')" -lt 3000 ]; do sleep 60; done
  flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I $*" > $out 2>&1
  echo "$out exit $?"
}
# spectator table of F11 (single-code there), referee code
run r1_Z1_spec3_n8.out  r1_k0_ref.py spec Z1 W 8  3:0,-,-,-
run r1_Z1_spec3_n10.out r1_k0_ref.py spec Z1 W 10 3:0,-,-,-
run r1_Z1_spec4_n8.out  r1_k0_ref.py spec Z1 W 8  4:0,-,-,-
run r1_Z1_spec4_n10.out r1_k0_ref.py spec Z1 W 10 4:0,-,-,-
run r1_Z2_spec2_n8.out  r1_k0_ref.py spec Z2 W 8  2:0,-,-,-
run r1_Z2_spec2_n10.out r1_k0_ref.py spec Z2 W 10 2:0,-,-,-
run r1_Z3_spec3_n8.out  r1_k0_ref.py spec Z3 W 8  3:0,-,-,-
run r1_Z3_spec2_n8.out  r1_k0_ref.py spec Z3 W 8  2:1,-,-,-
# triangle rays T2, T3 (order 16, as F13's T1)
run r2_T2_16.out r2_rays_ref.py T T2 16 0.1 0.01 0.001
run r2_T3_16.out r2_rays_ref.py T T3 16 0.1 0.01 0.001
# two transversely polarized legs (F11 v4), box n = 6 and 8
run r2_U2_adj_6.out r2_rays_ref.py U2 adj 6 0.03 0.01 0.003
run r2_U2_opp_6.out r2_rays_ref.py U2 opp 6 0.03 0.01 0.003
run r2_U2_adj_8.out r2_rays_ref.py U2 adj 8
# box rays B3, B4 (two directions), n = 6, with the WI projection at the smallest s
run r2_B3_6.out r2_rays_ref.py B B3 6 0.03 0.01 0.003 0.001 --wi
run r2_B4_6.out r2_rays_ref.py B B4 6 0.03 0.01 0.003 0.001 --wi
# Z4 (worker code) at two of the five points, one order per run (moved here from the lenore queue: F12_w1p2, F12_w1p4)
for o in 6 8 10; do run w1_Z4_w0.5_q1_o$o.out w1_z4.py pt 0.5 1 $o; done
for o in 6 8 10; do run w1_Z4_w1_q0.4_o$o.out w1_z4.py pt 1 0.4 $o; done
# Y4 (referee code, two directions, F13 momenta) at n = 10, to show the n = 8 residual (1e-4 level) falls with order
run r1_Y4_M10_a.out r1_k0_ref.py pt Y4 M 10 1,1
run r1_Y4_M10_b.out r1_k0_ref.py pt Y4 M 10 2,1
