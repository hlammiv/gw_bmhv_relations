#!/bin/bash
# refF11 production runs; each chunk under the shared lock, one thread, 2 GB cap, < 1 h
cd "$(dirname "$0")"
L=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
export SE_H=0.22 SE_T=2.9 HT=0.1 OMP_NUM_THREADS=1
chunk() { out=$1; shift
  while [ $(free -m | awk '/Mem/{print $7}') -lt 2500 ]; do sleep 30; done
  flock $L timeout 3500 nice -n 19 bash -c "ulimit -v 2000000; $*" >> logs/$out 2>&1; }
chunk tail45_l8_std.out "python3 -I -u run.py tail 8 45 EE std 2g6; python3 -I -u run.py tail 8 45 cc std 2g6"
chunk tail45_l8_rot.out "python3 -I -u run.py tail 8 45 EE rot 2g6; python3 -I -u run.py tail 8 45 cc rot 2g6"
chunk tail45_l16_rot.out "python3 -I -u run.py tail 16 45 EE rot 2g6; python3 -I -u run.py tail 16 45 cc rot 2g6"
chunk k0.out "for l in 8 16 32; do python3 -I -u run.py tail \$l 90 EE k0 2g6; python3 -I -u run.py tail \$l 90 cc k0 2g6; done"
chunk xi.out "python3 -I -u run.py xi 0 2g6; python3 -I -u run.py xi 2 2g6"
echo BATCH DONE >> logs/batch.done
