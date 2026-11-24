#!/bin/bash
# refL9 (referee of GG4/L9). Each step under the shared lock, single thread, <2 GB.
# Total CPU ~1.5 h (GGG dressed triangle dominates). FORM scratch in fw/ (gitignored).
set -e
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
W() { flock $LOCK timeout 3500 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $*"; }
python3 -I tests.py > tests.out                                   # reduction formula, H, Monte-Carlo hat moments
W python3 -I run.py rgc1 ggg1 rgcS2 rgk1                         # version 1 (one-shot FORM product, global Laurent)
W REFL9_FAST=1 python3 -I run.py rgc1 rgcS2 rgkS2 ggg1           # version 2 (stepwise FORM, term-by-term Laurent)
W REFL9_FAST=1 python3 -I run.py gggS2                           # dressed GGG (~45 min)
W REFL9_FAST=1 REFL9_CTT=0 python3 -I run.py rgcS2 gggS2         # sensitivity: BM finite transverse term off
python3 -I analysis.py > analysis.out
python3 -I sens.py > sens.out
# NB: version-1 FORM files in fw/ were overwritten by version 2 (same tags); res.pkl keeps the version-1 results.
