#!/bin/sh
# Track J4f: Y^6 test of the subtracted mode rule (B9 / J4).  Local part (shared lock, nice 19, 2 GB, 1 thread):
#   v1  bar-moment tables: direct table vs calc/refM3b/barmom.py; rule chain at r = 1; Gaussian check at r = 9/25
#   v2  two-loop validation of the FORM/Forcer pipeline: x[Y^4] groups (rule and direct) vs J4d/J4c and Paper II
#   y6_rule A, B   x[Y^6]: all 50 groups by the rule R_j (+ (H2) check); the c_f / x^(2) terms directly
#   v3  every insertion-type forest term (rule hard region): Forcer pipeline vs the calc/trackJ4d engine, xi = 2
#   v4  direct d-dim value of every insertion-type group through the calc/trackJ4d engine vs the rule, xi = 2
#   v5  generated one- and two-loop singular counterterms vs Paper II (general xi)
#   y6_tables, y6_summary   per-group table; totals, Paper II comparison, direct (lenore) comparison
# Remote part (lenore queue, one job per graph; results rsynced into fw/):
#   J4f_dir_<graph>  (J4F_XI1=1, Feynman gauge)  and  J4f_dirg_<graph> (general xi):  python3 -I y6_direct.py <graph>
# Results are cached in fw/cache (content-hashed), so the steps can be re-run piecewise.
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
flock $LOCK timeout 3600 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1
python3 -I v1_tables.py > v1_tables.out 2>&1
python3 -I v2_twoloop.py > v2_twoloop.out 2>&1
python3 -I y6_rule.py A > y6_rule_A.out 2>&1
python3 -I y6_rule.py B > y6_rule_B.out 2>&1
python3 -I v3_engine_check.py > v3_engine_check.out 2>&1
python3 -I v4_direct_engine.py > v4_direct_engine.out 2>&1
python3 -I v5_counterterms.py > v5_counterterms.out 2>&1
python3 -I y6_tables.py > y6_tables.out 2>&1
python3 -I y6_summary.py > y6_summary.out 2>&1
'
