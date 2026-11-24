#!/bin/bash
# Referee J6d.  box_ref.py nh=10 takes ~20 min (128x128 matrices); nh=0..8 take ~2 min in total.
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
mkdir -p fw
flock $LOCK timeout 3600 nice -n 19 bash -c 'ulimit -v 2000000; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1;
  for n in 0 2 4 6 8 10; do python3 -I box_ref.py $n; done;
  python3 -I box_int.py > box_int.out; python3 -I misc_ref.py > misc_ref.out; python3 -I w_ref.py > w_ref.out'
