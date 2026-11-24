#!/bin/bash
# J13e: open/closed two-loop penguin-class insertions in HV(tau) and NDR, L x A class (split-BMHV engine).
# FORM 4.3.1 + Forcer, one thread, < 300 MB; about 10 min in total (each FORM program ~1 s; bar-moment table
# fw/bm5.txt generated once, ~2 min).  Results cached in fw/*.json (delete fw/ to recompute from scratch).
set -e
cd "$(dirname "$0")"
LOCK=${LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock}
W() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $*"; }
for s in one closed open la; do W python3 -I main.py $s > /dev/null; done   # writes main_<s>.out
W python3 -I check_g5odd.py > /dev/null   # referee item 4: gamma5-odd NDR traces drop out (writes check_g5odd.out, ~2 min)
