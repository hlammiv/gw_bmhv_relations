#!/bin/bash
# refL6: independent referee recomputation of J9 / Track L6 (psibar(p) G(p) psi(0), pure-gauge colours, general xi,
# NDR and BMHV).  Own generator (graphs.py), colour (colour.py, explicit SU(N), N=2..6), hat moments (hat.py, Wishart
# test-function derivation + Monte Carlo), FORM/Forcer emitter (build.py).  Nothing imported from calc/trackL*.
# Wrap the heavy steps with the shared lock.  Total ~25 min (graph enumeration ~10 min once, cached), < 300 MB.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
PY="nice -n 19 python3 -I"
$PY hat.py 7 > hat7.log 2>&1 && $PY hat.py 3 mc > hat3.log 2>&1 && $PY mkhat.py || exit 1
$PY count.py > count.out 2>&1
for j in "S 1 N" "S 1 B" "G 1 N" "V 1 N" "V 2 N" "V 1 B" "V 2 B"; do set -- $j; $PY run.py $1 $2 $3 > $1$2$3.out 2>&1 || exit 1; done
$PY analysis.py > analysis.out 2>&1
$PY zcheck.py > zcheck.out 2>&1
tail -1 analysis.out
