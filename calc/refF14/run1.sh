#!/bin/bash
# run one command under the shared desktop lock (one thread, nice 19, 2 GB), waiting for free memory
cd "$(dirname "$0")"
while [ "$(free -m | awk '/Mem:/{print $7}')" -lt 3000 ]; do sleep 60; done
exec flock /tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $*"
