#!/bin/sh
# usage: run1.sh script.py  -> script.out ; shared lock, nice 19, 2 GB
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
s=$1; o=${s%.*}.out
case "$s" in
  *.py) flock $LOCK timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 python3 -I $s" > $o 2>&1 ;;
  *.wl) flock $LOCK timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 wolframscript -file $s" > $o 2>&1 ;;
esac
