#!/bin/sh
# second pass (after the rrule.py fix): rule, depth check, comparison
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
flock $LOCK timeout 3600 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1
python3 -I rrule.py > rule.out 2>&1
python3 -I depthcheck.py > depthcheck.out 2>&1
python3 -I compare.py > compare.out 2>&1
'
