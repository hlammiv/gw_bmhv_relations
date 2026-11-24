#!/bin/bash
# chunked heavy run: each attempt holds the shared lock for at most 1 h; FORM results are cached in fw/ (.res.ok),
# so a timed-out attempt resumes where it stopped.  Usage: ./bg_ggge.sh [orders, default "2 c"]
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
export L9_SPLIT=${L9_SPLIT:-1}   # one FORM job per projection for uncached chunks (see run.py)
for ord in ${@:-2 c}; do
  for attempt in 1 2 3 4 5 6; do
    while [ "$(free -m | awk 'NR==2{print $7}')" -lt 3000 ]; do sleep 60; done
    flock $LOCK timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 python3 -I -u run.py GGGE B Q $ord > run_GGGEBQ$ord.out 2>&1" && break
    echo "attempt $attempt for order $ord ended without completion" >> bg_ggge.log
  done
done
echo finished >> bg_ggge.log
