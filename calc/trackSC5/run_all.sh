#!/bin/bash
# SC5: second codes for G12/J13c (singlet C_F C_A pieces) and G11 (HV at the RI-(S)MOM point).
# python3 (numpy, sympy) + FORM 4.3.1 / Forcer, one thread, < 2 GB; every chunk below is < 1 h and runs under
# the shared lock.  FORM results are cached per graph in res/*.json (delete res/ to recompute from scratch).
set -e
cd "$(dirname "$0")"
LOCK=${LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock}
W() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $*"; }
P="python3 -I"
# (1) singlet chain: graph census + colour (20 s), small classes, two loops, three loops (~30 min in total)
$P singlet.py count > count.out 2>&1
for c in SE3 SEH L1 R0 R1a R1b L2a L2b L2c; do W $P singlet.py run $c; done > run_small.log 2>&1
W $P singlet.py run L3a 0 45  >  run_L3.log 2>&1
W $P singlet.py run L3a 45 90 >> run_L3.log 2>&1
W $P singlet.py run L3b 0 40  >> run_L3.log 2>&1
W $P singlet.py run L3b 40 80 >> run_L3.log 2>&1
W $P singlet.py run L3c       >> run_L3.log 2>&1
W $P singlet.py run L3d       >> run_L3.log 2>&1
$P combine.py > combine.out 2>&1
# (2) HV one-loop B_K vertex at the SMOM / MOM points, two quadrature orders (~ minutes each)
W $P hvsmom.py 160 > hvsmom_n160.out 2>&1
W $P hvsmom.py 240 > hvsmom_n240.out 2>&1
