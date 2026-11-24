#!/bin/bash
# run one referee script under the shared batch lock: ./run1.sh TAG script.py args...
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
tag=$1; shift
while [ "$(free -m | awk '/^Mem:/{print $7}')" -lt 3000 ]; do sleep 60; done
flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I $*" > out_$tag.txt 2>&1
echo "$tag exit $?"
