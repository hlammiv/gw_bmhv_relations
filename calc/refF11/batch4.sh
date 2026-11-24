#!/bin/bash
cd "$(dirname "$0")"
L=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
until grep -q "XICONV DONE" logs/xi_conv.out 2>/dev/null; do sleep 30; done
export OMP_NUM_THREADS=1 SE_H=0.22 SE_T=2.9 HT=0.1
flock $L timeout 3500 nice -n 19 bash -c "ulimit -v 2000000; python3 -I -u run.py tail 4 45 EE rot 2g6; python3 -I -u run.py tail 4 45 cc rot 2g6; SE_H=0.16 SE_T=3.0 python3 -I -u run.py tail 8 45 EE rot 2g6 1.0 2" >> logs/tail45_l4_rot.out 2>&1
echo L4 DONE >> logs/tail45_l4_rot.out
