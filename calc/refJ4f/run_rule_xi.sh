#!/bin/bash
# Referee J4f, general xi: the c_f/x^(2) terms and all 50 groups by the rule (hard region), plus the degree-12
# three-vector moment table for the direct jobs.  Locked, single thread, 2 GB.
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
flock $LOCK timeout 7200 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1 RJ_XI=xi
python3 -I val2.py > val2_xi.out 2>&1
python3 -I -c "import sys; sys.path.insert(0,\".\"); import rp; rp.momtable3(12)"
for g in g021435 g021534 g031425 g031524 g041235 g041325 g041523 g051234 g051324 g051423; do
  for s in 0 1 2 3 4; do python3 -I y6.py rule $g $s; done
done > y6_rule_xi.out 2>&1
python3 -I y6.py others > y6_others_xi.out 2>&1
'
