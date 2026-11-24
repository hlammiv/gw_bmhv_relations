#!/bin/bash
cd "$(dirname "$0")"
L=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
until grep -q "L4 DONE" logs/tail45_l4_rot.out 2>/dev/null; do sleep 30; done
export OMP_NUM_THREADS=1 SE_H=0.22 SE_T=2.9 HT=0.1
flock $L timeout 3500 nice -n 19 bash -c "ulimit -v 2000000; python3 -I -u run.py xi 1 2g10 0; python3 -I -u run.py xi 0 2g10 0,3; python3 -I -u run.py xi 0 2g8 1,2" >> logs/xi_conv2.out 2>&1
echo XI2 DONE >> logs/xi_conv2.out
