#!/bin/bash
# Track J5n: three-loop S2^2 colours of T (gluon), Gt (ghost), V (cbar G(0) c), BMHV and NDR, general xi.
# FORM 4.3.1 + Forcer (patched forcer.h copy in forcer_j5n/, one added exact G-function identity), one thread.
# Usage: ./run_all.sh [runs|check|analysis|all]   (wrap the 'runs' step in the shared lock; ~30 min single core)
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 J5N_CHUNK=1
PY="python3 -I -u"
what=${1:-all}
if [ "$what" = all ] || [ "$what" = runs ]; then
  for s in B N; do
    for f in GG G CGC; do
      for c in L1 L2 L2P; do $PY j5n.py $f $s $c > log_$f${s}_$c.txt 2>&1 || { echo "FAILED $f $s $c"; exit 1; }; done
    done
    for job in "GG A" "GG B" "GG C" "GG D" "GG E" "GG G" "G A" "CGC A" "CGC B" "CGC D"; do
      set -- $job
      $PY j5n.py $1 $s $2 > log_$1${s}_$2.txt 2>&1 || { echo "FAILED $1 $s $2"; exit 1; }
      echo "done $1 $s $2: $(tail -n 1 log_$1${s}_$2.txt)"
    done
    $PY ftri.py $s > log_GG${s}_F.txt 2>&1 || { echo "FAILED F $s"; exit 1; }
    echo "done F $s: $(tail -n 1 log_GG${s}_F.txt)"
  done
fi
if [ "$what" = all ] || [ "$what" = check ]; then
  $PY check_dress.py > check_dress.out 2>&1
  tail -n 1 check_dress.out
  # abelian limit: Papers I/II one-loop gauge finite term and Paper II kinetic counterterm (L7_SW=1), vs E15
  for c in L1 L2 D G; do L7_SW=1 $PY j5n.py GG B $c > log_GGB_${c}_sw.txt 2>&1; done
  $PY abelian_check.py > abelian_check.out 2>&1
  tail -n 1 abelian_check.out
fi
if [ "$what" = all ] || [ "$what" = analysis ]; then
  $PY analysis.py > analysis.out 2>&1
  $PY analysis.py conv > conversion.out 2>&1
  grep -c PASS analysis.out conversion.out; grep FAIL analysis.out conversion.out
fi
