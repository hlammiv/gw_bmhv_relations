#!/bin/bash
# Track L7 (J9b): two-loop BMHV psibar psi, psibar G psi (two kinematics) and Rbar c psi at an external momentum
# with an evanescent part, p = pbar + phat, to O(eta), eta = phat^2/p^2; pure-gauge colours (cls P) and S2 colours
# (cls S, one closed fermion loop + BM's one-loop S2 counterterms); symbolic xi.  FORM 4.3.1 + Forcer, one thread,
# small buffers (calc/trackM4/form_hdr.txt).  Whole chain a few minutes.
# Usage: ./run_all.sh [all|hat|runs|analysis|sens|conv]   (heavy steps to be wrapped with the shared lock by the caller)
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
PY="nice -n 19 python3 -I"
what=${1:-all}
if [ "$what" = all ] || [ "$what" = hat ]; then
  $PY hatmom.py 7 > hatmom.log 2>&1 || exit 1                 # degree-7 table (copy of refL5/hatmom.py), ~4 min
  $PY hatmom_phat_check.py > hatmom_phat_check.out 2>&1 || exit 1
fi
if [ "$what" = all ] || [ "$what" = runs ]; then
  $PY count.py > count.out 2>&1 || exit 1
  $PY check_routing.py > check_routing.out 2>&1 || exit 1
  for job in "S 1 B P" "V 1 B P" "V 2 B P" "R 1 B P" "R 2 B P" \
             "S 1 N S" "S 1 B S" "V 1 N S" "V 1 B S" "V 2 N S" "V 2 B S" "R 1 N S" "R 1 B S" "R 2 N S" "R 2 B S" "G 1 N S" "G 1 B S"; do
    set -- $job
    $PY run.py $1 $2 $3 $4 > $1$2$3$4.out 2>&1 || { echo "FAILED $job"; exit 1; }
    echo "done $job: $(tail -1 $1$2$3$4.out)"
  done
fi
if [ "$what" = all ] || [ "$what" = analysis ]; then
  $PY oneloop_check.py > oneloop_check.out 2>&1 || exit 1
  $PY analysis.py > analysis.out 2>&1 || exit 1
  $PY poles.py > poles.out 2>&1 || exit 1
  grep -c PASS analysis.out; grep FAIL analysis.out
fi
if [ "$what" = all ] || [ "$what" = sens ]; then
  # sensitivity test: BM's evanescent one-loop S2 gluon counterterm (S2/3ep) Gbar dhat^2 Gbar switched off
  for job in "S 1 B S" "V 2 B S" "R 2 B S" "G 1 B S"; do
    set -- $job
    L7_NO_CTE=1 $PY run.py $1 $2 $3 $4 > $1$2$3$4x.out 2>&1 || { echo "FAILED $job"; exit 1; }
  done
  $PY sens.py > sens.out 2>&1 || exit 1
fi
if [ "$what" = all ] || [ "$what" = conv ]; then
  # convention test (referee revision): BM's transverse finite one-loop S2 gluon counterterm -(5/6) S2 Sbar_GG dropped
  # (SW = 2312.11291 convention); about 1 min
  for job in "S 1 B S" "G 1 B S" "V 2 B S"; do
    set -- $job
    L7_SW=1 $PY run.py $1 $2 $3 $4 > $1$2$3$4w.out 2>&1 || { echo "FAILED $job"; exit 1; }
  done
  $PY conv.py > conv.out 2>&1 || exit 1
fi
