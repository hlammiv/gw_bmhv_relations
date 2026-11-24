#!/bin/bash
# Track L10: run chunks locally under the shared lock (one thread, < 2 GB, nice 19).
# usage: runlocal.sh RUN [L1|L2|chunk numbers...]
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
flock $LOCK timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; python3 -I run.py form $*"
