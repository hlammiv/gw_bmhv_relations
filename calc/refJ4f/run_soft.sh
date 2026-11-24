#!/bin/bash
# Referee J4f: all 50 groups by the referee's rule with soft regions, at RJ_XI=$1; then totals.
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
export RJ_XI=$1
flock $LOCK timeout 7200 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1
for g in g021435 g021534 g031425 g031524 g041235 g041325 g041523 g051234 g051324 g051423; do
  for s in 0 1 2 3 4; do python3 -I soft.py $g $s; done
done > y6_rulefull_xi$RJ_XI.out 2>&1
python3 -I total_rule.py > y6_total_rule_xi$RJ_XI.out 2>&1
'
