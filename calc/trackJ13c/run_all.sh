#!/bin/bash
# J13c runs: FORM 4.3.1 + Forcer, one thread, nice 19, ulimit -v 2 GB, each chunk under the shared flock.
# Results are cached per graph in results/*.json (a rerun only redoes missing graphs).
# Total Forcer time about 40 min (L3: 206 graphs, 1-40 s each, < 100 MB each); everything else ~2 min.
set -e
cd "$(dirname "$0")"
LOCK=${LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock}
W() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $*"; }
P="python3 -I"
$P runs.py count > count.out 2>&1
for c in SE1 L1 R0 R1 L2 N0 N1 N2; do W $P runs.py run $c; done > run_small.log 2>&1
W $P runs.py run L3 0 89 > run_L3a.log 2>&1
W $P runs.py run L3 90 169 > run_L3b.log 2>&1
W $P runs.py run L3 170 205 > run_L3c.log 2>&1
$P combine.py > combine.out 2>&1          # singlet chain, gluon states (Z_5^s, Z_MS^s C_F C_A, C_F^2)
$P zns_qcd.py > zns_qcd.out 2>&1          # non-singlet quark vertex, QCD two loops
