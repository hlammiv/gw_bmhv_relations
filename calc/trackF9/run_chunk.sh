#!/bin/bash
# Track F9: one compute chunk under the shared lock (one thread, 2 GB cap, < 1 h).  usage: run_chunk.sh <outfile> <script> [args]
cd "$(dirname "$0")"
L=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
out=$1; shift
while [ "$(free -m | awk '/^Mem:/{print $7}')" -lt 2500 ]; do sleep 30; done
flock $L timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -u -W ignore $*" >> "$out" 2>&1
