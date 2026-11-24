#!/bin/sh
# Track L5: three gaps of Track L (z_psi conversion constants from the L4 vertex data; second-kinematics checks of L3
# on the calc/refL2b engine; gluon C2 S2 with explicit SU(N) colour).  python3 + sympy + numpy, single process,
# < 300 MB, about 1 min in total.  Engine eng/ = copy of calc/refL4/eng (= calc/refL2b engine); rules.py = copy of
# calc/refL3/rules.py.  zpsi.py reads calc/refL4/Kres.pkl.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
nice -n 19 python3 -I zpsi.py          > zpsi.out          || exit 1
nice -n 19 python3 -I kin2.py          > kin2.log  2>&1    || exit 1
nice -n 19 python3 -I analysis_kin2.py > /dev/null         || exit 1
nice -n 19 python3 -I gluonS2.py       > gluonS2.log 2>&1  || exit 1
tail -1 zpsi.out; tail -1 analysis_kin2.out; grep summary gluonS2.out
