#!/bin/bash
# Track M3 (python/sympy/mpmath + wolframscript for one script).  Uses calc/trackM2 (engine, twoloop,
# triangle, outer, bm) and calc/trackM (m_gen.wl) unchanged.  Total about 1.5 h on 8 cores, < 3 GB.
set -e
cd "$(dirname "$0")"
P="python3 -I"
$P kite_test.py            > kite_test.out 2>&1          # F2x reduction vs engine.F2 (c5 = 0), closed form
$P master_test.py          > master_test.out 2>&1        # Kotikov master vs F2 at a=1,2,3; tower; Taylor coefficients
$P dressed_tree_test.py    > dressed_tree_test.out 2>&1  # dressed.py wrapper reproduces twoloop.py at u=0
$P fermion2.py             > fermion2.out 2>&1           # one-loop and two-loop (Y^2 TrY^2) fermion counterterms vs Papers I/II
# $P run_dressed.py  (superseded by trY5trY2_form.py; not completed)
# $P trY5trY2.py     (needs dressed_vals.pkl from run_dressed.py; superseded)
# $P trY7_ct.py  (superseded by trY7_ct_form.py; the M2-engine version is too slow)
wolframscript -file ndr_order_e.wl > ndr_order_e.out 2>&1  # item 2: reading-point blobs through O(e) (Track M generator)
$P ndr1_u.py               > ndr1_u.out 2>&1             # item 2: u-independence, one loop, exact
$P ndr2_check.py           > ndr2_check.out 2>&1         # item 2: independent python two-loop reading-point blobs
$P item2_reading.py        > item2_reading.out 2>&1      # item 2: x for Larin / Bose-average / other prescriptions
# --- FORM/Forcer part (needs ~/opt/form/bin/form and ~/opt/src/forcer; single-threaded)
$P hatmom_mc.py            > hatmom_mc.out 2>&1          # Monte Carlo check of the hat-moment table
$P gen3_test.py 1          > gen3_test1.out 2>&1         # calibration: triangle
$P gen3_test.py 2          > gen3_test2.out 2>&1         # check: two-loop blob = calc/trackM2
$P trY7_genuine.py $(seq 0 89) > trY7_genuine.log 2>&1   # genuine three-loop TrY^7 graphs (about 1 h)
$P trY7_genuine.py         > trY7_genuine.out 2>&1       # sum
$P trY7_ct_form.py         > trY7_ct_form.out 2>&1       # counterterm graphs, checks, total K3[TrY^7]
$P trY5trY2_form.py        > trY5trY2_form.out 2>&1      # TrY^5 TrY^2 with Forcer (ex insertion)
