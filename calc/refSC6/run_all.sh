#!/bin/bash
# refSC6: referee recomputation of the E8 GG S2 entries (two-loop BMHV, Taylor in phat), own code.
# moments.py 5 mc -> moments.h (+ MC check, ~10 min); gg.py runs one FORM/Forcer job per graph (cache fw/*.pkl);
# ana.py -> ana.out.  Single thread, < 2 GB, under the shared lock.
set -e
cd "$(dirname "$0")"
LOCK=${LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock}
W() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $*"; }
W python3 -I moments.py 5 mc > moments.out 2>&1
W python3 -I moments.py header
W "python3 -I gg.py ndr B1 && python3 -I gg.py bm B1 C1 C3 C4 C6 C7 G1 G2 G3 G4 G6 > run_bm.out 2>&1"
python3 -I ana.py > ana.out 2>&1
grep "PASS [0-9]" ana.out
