#!/bin/bash
cd /home/hlamm/Desktop/Ideas/contin_gw/calc/refF12
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
for c in B1 B1x B2 B3 B4; do
  while [ $(free -m | awk '/Mem:/{print $7}') -lt 3000 ]; do sleep 60; done
  flock $LOCK timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 python3 -I r1_box_wi.py $c 12 16 20" > r1_box_wi_$c.out 2>&1
done
