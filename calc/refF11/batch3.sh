#!/bin/bash
# refF11: accuracy of the LL 4D x 4D part S00 (K1: kh = 0, must vanish; K0 at finer rules)
cd "$(dirname "$0")"
L=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
until grep -q "CONV DONE" logs/conv.out 2>/dev/null; do sleep 30; done
export OMP_NUM_THREADS=1
flock $L timeout 3500 nice -n 19 bash -c "ulimit -v 2000000; \
 SE_H=0.22 SE_T=2.9 HT=0.1 python3 -I -u run.py xi 1 2g6 0; \
 SE_H=0.22 SE_T=2.9 HT=0.1 python3 -I -u run.py xi 0 2g8 0; \
 SE_H=0.16 SE_T=3.0 HT=0.1 python3 -I -u run.py xi 0 2g6 0" >> logs/xi_conv.out 2>&1
echo XICONV DONE >> logs/xi_conv.out
