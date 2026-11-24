#!/bin/bash
# Referee J4f, Feynman gauge: all 50 three-loop groups direct and by the rule (hard region), the
# c_f / x^(2) terms, the total against Paper II.  Locked, single thread, 2 GB.
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
flock $LOCK timeout 3600 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1 RJ_XI=1
python3 -I val2.py > val2_xi1.out 2>&1
for g in g021435 g021534 g031425 g031524 g041235 g041325 g041523 g051234 g051324 g051423; do
  for s in 0 1 2 3 4; do
    python3 -I y6.py group $g $s
    python3 -I y6.py rule $g $s
  done
done > y6_groups_xi1.out 2>&1
python3 -I y6.py others > y6_others_xi1.out 2>&1
python3 -I y6.py total > y6_total_xi1.out 2>&1
'
