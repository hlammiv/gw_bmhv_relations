#!/bin/bash
# Referee J5 (sympy + FORM 4.3.1/Forcer, one thread, < 2 GB).  About 20 min single core; wrap in the shared compute lock.
set -e
cd "$(dirname "$0")"
P="python3 -I"
$P rg.py > rg.out 2>&1                 # RG bookkeeping
$P hatmom.py 5 > hatmom.out 2>&1       # hat-moment table fw/hm5.txt (+ self checks), ~1 min
$P run.py two > two.out 2>&1           # two-loop TrY^4 calibration (E5)
$P run.py three NDR > three_NDR.log 2>&1
$P run.py three BMHV > three_BMHV.log 2>&1
$P run.py three sum > three.out 2>&1   # T2T4: poles, logs, b2, 2312.11291 (transverse + longitudinal)
$P const3.py > const3.out 2>&1         # z_A^(3)[T2T4], F(xi)
$P run6.py NDR > six_NDR.log 2>&1
$P run6.py BMHV > six_BMHV.log 2>&1    # ~15 min
$P run6.py sum > six.out 2>&1          # T6: poles, logs, 2312.11291
