#!/bin/bash
# SC6: second computation of the C_A S_2 gauge-sector entries of E8 (GG evanescent poles at general xi) and E21
# (GGG poles, Delta_GGG, n_3).  python3 (numpy, sympy) + FORM 4.3.1 / Forcer, one thread, < 2 GB, every locked
# chunk < 1 h.  Per-graph FORM results are cached in res/ (delete a file there to recompute that graph).
# Usage: ./run_all.sh [all|tables|oneloop|gg|ggg|analysis]
set -e
cd "$(dirname "$0")"
LOCK=${LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock}
W() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $*"; }
P="python3 -I -u"
what=${1:-all}
if [ "$what" = all ] || [ "$what" = tables ]; then
  W $P hatmom.py 7 > hatmom.out 2>&1          # Fischer-duality hat moments -> hatmom.h (10 s)
  W $P hatmom.py mc > hatmom_mc.out 2>&1      # Monte-Carlo check of the table
  $P count.py > count.out 2>&1                # graph census
fi
# each stage below runs inside ONE lock acquisition (stage cost: oneloop ~2 min, GG ~?, GGG chunks < 1 h)
mkjobs() { for j in "$@"; do set -- $j; echo "$P run.py $j > run_$1_$2_$3.out 2>&1;"; done; }
if [ "$what" = all ] || [ "$what" = oneloop ]; then
  W "$(mkjobs "GG YM1 ndr" "GG F1 ndr" "GG F1 taylor" "GG CT1 ndr" "GG CT1 taylor" \
          "GGG YM1 ndr" "GGG F1 ndr" "GGG F1 bar" "GGG CT1 ndr" "GGG CT1 bar") true"
fi
if [ "$what" = all ] || [ "$what" = gg ]; then
  W "$(mkjobs "GG S2 ndr" "GG S2 taylor") true"
fi
if [ "$what" = all ] || [ "$what" = ggg ]; then
  W "$(mkjobs "GGG S2 ndr") true"
  W "$(mkjobs "GGG S2 bar") true"
fi
if [ "$what" = all ] || [ "$what" = analysis ]; then
  $P analysis.py > analysis.out 2>&1
  grep -c PASS analysis.out; grep FAIL analysis.out || true
fi
