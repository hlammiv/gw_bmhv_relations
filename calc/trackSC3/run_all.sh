#!/bin/bash
# Track SC3 (second computations, batch 2).  python3 (sympy, numpy) + FORM 4.3.1 / Forcer, one thread, < 2 GB.
# Every chunk below is < 1 h; wrap each in the shared compute lock when other jobs run:
#   flock $LOCK timeout 3600 nice -n 19 bash -c 'ulimit -v 2000000; OMP_NUM_THREADS=1 <cmd>'
# Results of the FORM runs are cached in res/ (one json per graph); delete res/ to recompute from scratch.
set -e
cd "$(dirname "$0")"
P="python3 -I"
$P mom.py 5 > mom.out 2>&1                 # sequential-frame bar-moment table (degree 5, 462 entries), ~1 min
# (1) F6: H (through q^2) and S2, Feynman part, (1-xi) DIRECT and WI-REDUCED; ~15 min
$P f6.py run H  > f6_run_H.log 2>&1
$P f6.py run S2 > f6_run_S2.log 2>&1
$P f6.py sum    > f6.out 2>&1
# (2a) E15, T6 part: NDR (15 three-loop orderings), BMHV (15 + counterterm graphs); ~25 min
$P e15_t6.py NDR   > e15_t6_NDR.log 2>&1
$P e15_t6.py BMHV1 > e15_t6_BMHV.log 2>&1
$P e15_t6.py sum   > e15_t6.out 2>&1
# (2b) E15, z_A^(3)[T2T4]: dressed two-loop orderings, both projections; ~15 min
$P e15_t2t4.py NDR  > e15_t2t4_NDR.log 2>&1
$P e15_t2t4.py BMHV > e15_t2t4_BMHV.log 2>&1
$P e15_t2t4.py sum  > e15_t2t4.out 2>&1
# (3) G12: quenched <A J5 A> through three loops (2 + 12 + 90 graphs, ~15 min) and the Furry pairs (seconds)
$P g12.py furry   > g12_furry.out 2>&1
$P g12.py run L1  > g12_run.log 2>&1
$P g12.py run L2 >> g12_run.log 2>&1
$P g12.py run L3a >> g12_run.log 2>&1
$P g12.py sum     > g12.out 2>&1
# (4) C2: momentum-dependent four-photon function, 4D symmetric integration (numpy quadrature), ~5 min
$P c2_box.py > c2_box.out 2>&1
$P c2_tower.py > c2_tower.out 2>&1           # C2 revision: conditional convergence, massive surface flux, summation by parts, ~2 min
