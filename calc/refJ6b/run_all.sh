#!/bin/sh
# Referee J6b (own code). FORM step < 1 s (unwrapped, as FORM does not start under ulimit -v 2000000);
# sympy assembly ~50 s, wrapped with the shared compute lock.
cd "$(dirname "$0")"
LOCK=${COMPUTE_LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock}
mkdir -p fw
$HOME/opt/form/bin/form -t fw r1_blocks.frm > r1_blocks.out 2>&1 && echo "r1 ok"
flock "$LOCK" timeout 3600 nice -n 19 bash -c 'ulimit -v 2000000; OMP_NUM_THREADS=1 python3 -I r2_assemble.py > r2_assemble.out 2>&1' && echo "r2 ok"
