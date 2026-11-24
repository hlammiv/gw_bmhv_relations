#!/bin/sh
# Referee J4e: one locked single-thread job (results cached in fw/, a re-run only redoes what is missing).
#   wmom.py        own O(N) moment table (Wishart generating function) checks: r = N identity, r = 0, Monte Carlo
#   rgroups cal    x^(1), x^(2)[Y^2TrY^2] (vs Paper II), subgraph poles kS1, kS2, kV1, kV2
#   rgroups two    two-loop x[Y^4], all six groups direct + c_f graphs, vs Paper II and J4d rule
#   rrule          R_i s2 and R_o s2 by the rule (own hard-region tensor code + own soft factorisation)
#   rgroups three  the twelve three-loop groups direct (crossed first)
#   rgroups extras F1, F2, T1, T2
#   depthcheck     Forcer expansion depth +1 on X_l s1, X_l s3 (identical through ep^0)
#   compare        vs J4d rule and J4e worker direct, total vs J4d and Paper II
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
flock $LOCK timeout 5400 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1
python3 -I wmom.py > wmom_check.out 2>&1
python3 -I rgroups.py cal > cal.out 2>&1
python3 -I rgroups.py two > two.out 2>&1
python3 -I rrule.py > rule.out 2>&1
python3 -I rgroups.py three > three.out 2>&1
python3 -I rgroups.py extras > extras.out 2>&1
python3 -I depthcheck.py > depthcheck.out 2>&1
python3 -I compare.py > compare.out 2>&1
'
