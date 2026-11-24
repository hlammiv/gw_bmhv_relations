#!/bin/sh
# Track J6c: fermion-sector Slavnov-Taylor identity at one loop, conventional R_xi gauge (BRST), BMHV.
# FORM step < 1 s (unwrapped, as in calc/trackJ6b); the sympy step is wrapped (shared machine).
# Needs calc/trackJ6b/c1_vertex.out (run calc/trackJ6b/run_all.sh first if missing).
cd "$(dirname "$0")"
LOCK=${COMPUTE_LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock}
FORM=${FORM:-$HOME/opt/form/bin/form}
mkdir -p fw
run() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $1"; }
$FORM -t fw j1_blocks.frm > j1_blocks.out 2>&1 && echo "j1 ok (antifield vertex, rho-c pole, Delta-inserted alpha and ghost diagrams)"
run "python3 -I j2_assemble.py > j2_assemble.out 2>&1" && echo "j2 ok (regularized ST identity, E16 vs KSW, restoring counterterm for unequal xi)"
