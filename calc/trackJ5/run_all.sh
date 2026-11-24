#!/bin/bash
# Track J5 (sympy + FORM 4.3.1/Forcer, one thread, < 2 GB).  Total about 15 min single core.
# Wrap in the shared compute lock when other jobs run (see workflow notes).
set -e
cd "$(dirname "$0")"
P="python3 -I"
$P rg_predict.py > rg_predict.out 2>&1        # RG bookkeeping (no integrals), ~2 min
$P test1.py      > test1.out 2>&1             # one-loop calibration vs closed forms
$P twoloop.py    > twoloop.out 2>&1           # TrY^4 two-loop, general xi: E5 (199-61xi)/216 reproduced
$P threeloop.py NDR  > threeloop_NDR.log 2>&1 # dressed two-loop graphs, NDR (~4 min)
$P threeloop.py BMHV > threeloop_BMHV.log 2>&1 # dressed two-loop graphs, BMHV (~8 min)
$P threeloop.py sum  > threeloop.out 2>&1     # TrY^4 TrY^2 three-loop logs, b2 extraction, 2312.11291 poles
