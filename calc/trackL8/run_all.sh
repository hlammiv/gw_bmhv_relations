#!/bin/bash
# Track L8 (GG3): two-loop BMHV gauge sector with fermions at general xi.
#   GG  (gluon two-point, S2 colours C2 S2, CA S2; BMHV at p = pbar + phat to O(phat^2) in all local structures)
#   GGG (three-gluon vertex at (p,-p,0), phat = 0)
#   G   (ghost two-point, S2 colours, NDR only: Z-factor test of the NDR GGG poles)
# plus the one-loop pure-YM functions for the composition terms.  FORM 4.3.1 + Forcer, one thread, small buffers
# (calc/trackM4/form_hdr.txt).  Usage: ./run_all.sh [all|census|runs|analysis|msbar]; heavy steps are to be wrapped
# by the caller with the shared lock (flock ... nice -n 19, ulimit -v 2000000).
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
PY="nice -n 19 python3 -I -u"
what=${1:-all}
if [ "$what" = all ] || [ "$what" = census ]; then
  $PY count.py > count.out 2>&1 || exit 1
  $PY check_routing.py > check_routing.out 2>&1 || exit 1
fi
if [ "$what" = all ] || [ "$what" = runs ]; then
  for job in "GG N P 1" "GG B P 1" "GGG N P 1" "GGG B P 1" "GG N Q" "GG B Q" "GGG N Q" "GGG B Q" "G N S"; do
    set -- $job
    $PY run.py $@ > run_$1$2$3.out 2>&1 || { echo "FAILED $job"; exit 1; }
    echo "done $job: $(tail -1 run_$1$2$3.out)"
  done
fi
if [ "$what" = all ] || [ "$what" = analysis ]; then
  $PY analysis.py > analysis.out 2>&1 || exit 1
  grep -c PASS analysis.out; grep FAIL analysis.out
fi
if [ "$what" = all ] || [ "$what" = msbar ]; then
  # Forcer expansion-depth test: the BMHV GG two-loop projections with msbarexpand=5 must agree
  L8_MSBAR=5 $PY run.py GG B Q 2 > run_GGBQm5.out 2>&1 || exit 1
  $PY msbar_check.py > msbar_check.out 2>&1 || exit 1
fi
