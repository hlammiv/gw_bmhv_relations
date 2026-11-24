#!/bin/bash
# Track M6 (index F9, F8): regions of the three-loop gamma5-odd three-photon function and of the
# three-loop Y^2 TrY^5 vertex for q -> 0.  Pure python (numpy/scipy/sympy), no FORM.
# regions3.py and oq.py: seconds.  polytope3.py: qhull in 9 dimensions, up to ~0.5 GB and minutes
# per three-loop scalar graph (27 T7 classes, 27 V8CT); results cached in polytope3_cache.json.
# Status: T1 CT1 D2 CT2 T52 V8 done (polytope3.out); T7 and V8CT not yet run to completion.
set -e
cd "$(dirname "$0")"
ulimit -v 2000000
export OMP_NUM_THREADS=1
P="nice -n 19 python3 -I"
$P regions3.py > regions3.out 2>&1                                   # subgraph enumeration, all classes
$P oq.py       > oq.out 2>&1                                         # O(q) term from Bose symmetry + F9 pieces
$P polytope3.py T1 CT1 D2 CT2 T52 V8 V8CT T7 > polytope3.out 2>&1     # Newton-polytope check
