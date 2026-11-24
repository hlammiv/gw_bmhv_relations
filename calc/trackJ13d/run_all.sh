#!/bin/bash
# J13d runs.  FORM 4.3.1 + Forcer, one thread; results cached per graph/projection in results/*.json.
# Local (cheap, ~3 min): quark states (QT, KQ, PS), gluon self-energy (SE1, SE2), lhs L1, L2, rhs R0, R1, R2.
# Lenore (three-loop lhs L3, 419 graphs, 1 s - 2 min each): jobs J13d_L3_00..09 (round-robin split).
set -e
cd "$(dirname "$0")"
LOCK=${LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock}
W() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $*"; }
P="python3 -I"
W $P runs13d.py count > count.out 2>&1                      # graph generation + colour census
W "for c in QT KQ PS SE1 L1 R0 R1 L2 SE2 R2; do $P runs13d.py run \$c || exit 1; done" > run_small.log 2>&1
if [ "$1" = "lenore" ]; then
  # write L3 programs, ship, queue (results come back with: rsync + runs13d.py collect L3 DIR)
  W $P runs13d.py split L3 lenore/J13d_L3 10
  rsync -a lenore/ lenore_remote:contin_gw_remote/jobs/
  for j in 00 01 02 03 04 05 06 07 08 09; do
    ssh lenore_remote "echo J13d_L3_$j > ~/contin_gw_remote/queue/pending/\$(date +%s)_J13d_L3_$j"; sleep 1
  done
  exit 0
elif [ "$1" = "collect" ]; then
  for j in 00 01 02 03 04 05 06 07 08 09; do
    rsync -a lenore_remote:contin_gw_remote/jobs/J13d_L3_$j/ lenore/J13d_L3_$j/
    $P runs13d.py collect L3 lenore/J13d_L3_$j
  done
else
  W $P runs13d.py run L3 > run_L3.log 2>&1                 # local alternative, ~4 h
fi
W $P combine13d.py > combine.out 2>&1
W $P diag13d.py > diag.out 2>&1
python3 -I z3_rg_check.py > z3_rg_check.out 2>&1   # RG check of the Z_3 double pole (note Sec. 3)
