#!/bin/sh
# Track J4d: three-loop test of the subtracted mode rule (B9 / J4 remainder).  One locked job (shared lock,
# nice 19, 2 GB, 1 thread); about 10 minutes in total.
#   t1  calibration: one loop, generated photon counterterms, two-loop x[Y^2 TrY^2] (rule and direct vs Paper II)
#   t2  three loops, x[Y^2 (TrY^2)^2], complete: rule (j = 0,1,2) vs direct (exact) vs Paper II (xi = 1)
#   t3  two loops x[Y^4] (validation vs Paper II) and three loops x[Y^4 TrY^2]: rule, all 12 groups + finite /
#       no-site graphs, total vs Paper II (xi = 1); direct = rule for every rainbow-type group (6 three-loop)
#   t4  truncation check (NORD = 6 vs 8) of every xi = 1 group value; t2 repeated with NORD = 8
cd "$(dirname "$0")"
LOCK=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock
flock $LOCK timeout 3600 nice -n 19 bash -c '
ulimit -v 2000000; export OMP_NUM_THREADS=1
rm -f fw/t3_xi*_N*.txt
python3 -I t1_calib.py > t1_calib.out 2>&1
python3 -I t2_chain.py > t2_chain.out 2>&1
J4D_NORD=8 python3 -I t2_chain.py > t2_chain_N8.out 2>&1
python3 -I t3_y4t2.py > t3_y4t2.out 2>&1
J4D_NORD=8 python3 -I -c "import sys; sys.argv=[\"t3_y4t2.py\",\"1\"]; sys.path.insert(0,\".\"); import t3_y4t2 as M; M.run_xi(1)" > fw/t3_N8.log 2>&1
python3 -I t4_nord_check.py > t4_nord_check.out 2>&1
python3 -I t5_t2_remainder.py 0 1 2 3 > t5_t2_remainder.out 2>&1   # referee revision 1 (needs the t3 caches)
'
grep -h "Paper II\|direct - rule\|direct = rule\|differences" t1_calib.out t2_chain.out t3_y4t2.out t4_nord_check.out
diff t2_chain.out t2_chain_N8.out | grep -v "NORD\|done" | head
