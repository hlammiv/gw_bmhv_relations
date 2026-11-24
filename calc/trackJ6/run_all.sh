#!/bin/sh
# Track J6: electroweak application, one-loop fermion sector (about 3 min, < 1 GB, one thread).
# Shared machine: the two sympy steps are wrapped with the compute lock / nice / memory limit.
cd "$(dirname "$0")"
LOCK=${COMPUTE_LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock}
FORM=${FORM:-$HOME/opt/form/bin/form}
mkdir -p fw
run() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $1"; }
$FORM -t fw a1_delta.frm  > a1_delta.out  2>&1 && echo "a1 ok (Delta insertion, general T_L,T_R,That)"
$FORM -t fw b1_direct.frm > b1_direct.out 2>&1 && echo "b1 ok (direct BMHV - NDR self-energy and vertex)"
python3 -I b2_compare.py  > b2_compare.out 2>&1 && echo "b2 ok (method A vs method B')"
run "python3 -I a2_sm.py      > a2_sm.out      2>&1" && echo "a2 ok (SM generators)"
run "python3 -I a3_analyse.py > a3_analyse.out 2>&1" && echo "a3 ok (counterterms, H-covariance, literature anchors)"
run "python3 -I a4_left.py    > a4_left.out    2>&1" && echo "a4 ok (LEFT side, HV vs NDR)"
