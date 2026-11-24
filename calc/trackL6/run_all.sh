#!/bin/bash
# Track L6: two-loop psibar G psi vertex at psibar(p) G(p) psi(0) (and, as validation, at zero gluon momentum),
# fermion and ghost self-energies, Rbar c psi in two kinematics; pure-gauge colours C2^2, C2 CA, CA^2; symbolic xi;
# NDR and BMHV.  FORM 4.3.1 + Forcer, one thread, small buffers (calc/trackM4/form_hdr.txt), < 300 MB.
# Usage: ./run_all.sh [all|hat|runs|analysis]     (each heavy step is wrapped with the shared lock by the caller)
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
PY="nice -n 19 python3 -I"
what=${1:-all}
if [ "$what" = all ] || [ "$what" = hat ]; then
  $PY hatmom_refL5.py 6 > hatmom.log 2>&1 || exit 1       # hat-moment table (copy of calc/refL5/hatmom.py)
  $PY hatmom_check.py > hatmom_check.out 2>&1 || exit 1
fi
if [ "$what" = all ] || [ "$what" = runs ]; then
  $PY count.py > count.out 2>&1 || exit 1
  $PY check_routing.py > check_routing.out 2>&1 || exit 1
  for job in "S 1 N" "S 1 B" "V 2 N" "V 2 B" "V 1 N" "V 1 B" "G 1 N" "R 2 N" "R 2 B" "R 1 N" "R 1 B"; do
    set -- $job
    $PY run.py $1 $2 $3 > $1$2$3.out 2>&1 || { echo "FAILED $job"; exit 1; }
    echo "done $job: $(tail -1 $1$2$3.out)"
  done
fi
if [ "$what" = all ] || [ "$what" = analysis ]; then
  $PY analysis.py > analysis.out 2>&1 || exit 1
  grep -c PASS analysis.out; grep FAIL analysis.out
fi
