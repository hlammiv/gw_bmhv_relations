#!/bin/bash
# refF11 quadrature-convergence chunk: lam=16, theta=45, EE, rotated direction 3 (largest entry)
cd "$(dirname "$0")"
L=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
until [ -f logs/batch.done ]; do sleep 30; done
export OMP_NUM_THREADS=1
flock $L timeout 3500 nice -n 19 bash -c "ulimit -v 2000000; \
 SE_H=0.22 SE_T=2.9 HT=0.1 python3 -I -u run.py tail 16 45 EE rot 2g8 1.0 2; \
 SE_H=0.16 SE_T=3.0 HT=0.1 python3 -I -u run.py tail 16 45 EE rot 2g6 1.0 2; \
 SE_H=0.22 SE_T=2.9 HT=0.07 python3 -I -u run.py tail 16 45 EE rot 3g6 1.0 2" >> logs/conv.out 2>&1
echo CONV DONE >> logs/conv.out
