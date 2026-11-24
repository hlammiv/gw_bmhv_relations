#!/bin/sh
# refJ4c (referee of J4c / B9g): own BMHV engine + Forcer, direct x[C_F^2] (calibration) and x[C_F C_A] per group;
# rule R_j by hand for the gauge-loop group.  One locked job, ~1 min CPU (depth 3 and 4).
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
flock $LOCK timeout 3600 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1
python3 -I r0_hattable.py 5 fw/hattable.h
for D in 3 4; do python3 -I r2_gen.py one $D; for w in X R T G; do python3 -I r2_gen.py $w $D; done; python3 -I r3_combine.py $D > r3_combine_d$D.out 2>&1; done
python3 -I r4_rule_G.py > r4_rule_G.out 2>&1
'
