#!/bin/sh
# refL5: referee of Track L5 (trackL_gaps.tex).  Independent engine: FORM 4.3.1 + Forcer (massless propagator IBP),
# own builder gen.py, own BMHV hat-moment table (hatmom.py, Wishart derivation; MC check hatmom_mc.py).
# Nothing from calc/trackL5, calc/refL2b, calc/refL3, calc/refL4, calc/trackL2..4 is imported.
# One process at a time, nice 19, ulimit -v 2 GB, OMP_NUM_THREADS=1; total about 3 min.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
ulimit -v 2000000
mkdir -p work && cp form.set work/
P="nice -n 19 python3 -I"
$P hatmom.py 6           > hatmom.log 2>&1        || exit 1   # writes hatmom.h, hatmom.pkl
$P hatmom_mc.py          > hatmom_mc.out 2>&1     || exit 1
$P colour_check.py       > colour_check.out       || exit 1
$P zpsi_algebra.py       > zpsi_algebra.out       || exit 1   # claims 1, 2 (algebra)
$P run_vertex.py 1       > vertex_1.log 2>&1      || exit 1   # claim 3: kin1 (validation vs L3)
$P run_vertex.py 2       > vertex_2.log 2>&1      || exit 1   # claim 3: psibar(p) G(p) psi(0)
$P analysis_vertex.py    > analysis_vertex.out    || exit 1
$P furry_check.py        > furry_check.log 2>&1   || exit 1
$P run_gluon.py          > gluon.log 2>&1         || exit 1   # claim 5 (C2 S2 gluon), one-loop checks
$P run_se.py             > se2.log 2>&1           || exit 1   # Delta_psipsi[C2S2], K[C2S2]; -5/6, -5/4, 5/12 derived
grep summary zpsi_algebra.out analysis_vertex.out; grep -h summary furry_check.log gluon.log se2.log
