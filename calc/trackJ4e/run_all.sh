#!/bin/sh
# Track J4e: direct d-dim (FORM + Forcer) evaluation of every three-loop x[Y^4 TrY^2] group at p != 0, the
# finite / no-site graphs, the soft-region factorisation check, and the second-route total.  One locked job,
# single thread, nice 19, ulimit -v 2 GB; about 30 min (cached per FORM run in fw/pc_*.json).
#   barmom2.py 4    own bar-moment table, checks (r = N, hat/bar complement) to degree 4
#   groups.py cal   x^(1), x^(2)[Y^2 TrY^2] (vs Paper II), K-constants of the subgraphs (poles local)
#   groups.py two   two-loop x[Y^4], all six groups direct (crossed included) + finite graphs, vs Paper II
#   groups.py three twelve three-loop groups direct;  extras: F1, F2, T1, T2;  sum: vs J4d rule, group by group
#   hardfac.wl      (wolframscript) hard factors of the soft regions, closed form
#   softcheck.py    soft(R_i s2), soft(R_o s2), soft + T1, soft + T2
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
flock $LOCK timeout 7200 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1
python3 -I barmom2.py 4 > barmom2.out 2>&1
python3 -I groups.py cal > cal.out 2>&1
python3 -I groups.py two > two.out 2>&1
python3 -I groups.py three > three.out 2>&1
python3 -I groups.py extras > extras.out 2>&1
python3 -I groups.py sum > sum.out 2>&1
'
timeout 600 nice -n 19 wolframscript -file hardfac.wl > hardfac.out 2>&1
flock $LOCK timeout 3600 nice -n 19 bash -c 'ulimit -v 2000000; python3 -I softcheck.py > softcheck.out 2>&1'
grep -h "minus\|direct - rule\|every group\|TOTAL\|soft +\|soft (here) -" cal.out two.out sum.out softcheck.out
