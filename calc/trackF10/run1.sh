#!/bin/bash
# run one script under the shared batch lock, one thread, low priority, 2 GB cap:  ./run1.sh u1_box_wi [args]
cd "$(dirname "$0")"
LOCK=${F10_LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock}
s=$1; shift
out=$s.out; [ -n "$F10_TAG" ] && out=${s}_$F10_TAG.out
flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I $s.py $*" > $out 2>&1
echo "$s exit $?"
