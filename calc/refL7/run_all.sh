#!/bin/bash
# refL7: independent referee recomputation for J9b (calc/trackL7).  Own Feynman rules, own graphs, own hat averages
# (wg.py: O(N) Weingarten calculus, MC-tested in d=8), own projectors.  FORM 4.3.1 + Forcer, 1 thread, small buffers.
# Total runtime ~2 min, < 200 MB.  Wrap with the shared lock when running.
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1; PY="nice -n 19 python3 -I"
$PY mc_check.py > mc_check.out                       # Weingarten hat moments vs Monte Carlo (d=8, eta=0.3)
for s in one se v1 v2 gh rc; do $PY run.py $s > run_$s.log 2>&1 || exit 1; done
$PY run_c2ca.py > run_c2ca.log 2>&1 || exit 1        # C2 CA self energy (3g graph, d-dim YM self energy insertion)
$PY run_nonab.py > nonab.out 2>&1 || exit 1          # one-loop non-abelian vertex incl. phat^mu pbar-slash structure
$PY ym_vp.py > ym_vp.log 2>&1                        # exact d-dim YM gluon self energy (normalization input for run_c2ca)
$PY sens.py > sens.out 2>&1                          # evanescent S2 counterterm switched off
for a in one se v gr c2ca st L; do $PY ana_$a.py > ana_$a.out 2>&1; done
