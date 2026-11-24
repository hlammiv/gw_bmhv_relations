#!/bin/bash
cd /home/hlamm/Desktop/Ideas/contin_gw/calc/refF12
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
job() { # tag cfg case ns...
  local tag=$1; shift
  while [ $(free -m | awk '/Mem:/{print $7}') -lt 3000 ]; do sleep 60; done
  flock $LOCK timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 python3 -I r1_box_wi.py $*" > r1_box_wi_$tag.out 2>&1
}
job B1x_c2 B1x 2 12 16
job B2_c0 B2 0 16 20
job B2_c2 B2 2 16 20
job B3_c1 B3 1 14 18
job B4_c0 B4 0 10 14
