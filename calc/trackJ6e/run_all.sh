#!/bin/sh
# Track J6e: (a) KSW Higgs-sector restoring counterterms vs BMHV - NDR fermion loops (W mass shift);
# (b) SM-side W-gamma box with dimensional IR and general (tau, a, c_gamma, xi_A); (c) dimensional-IR beta/mu ratio.
# Total about 8 min of CPU on one thread, < 500 MB; the python steps are wrapped with the shared compute lock.
# d1_dimir.py reads calc/trackJ6b/c1_vertex.out (J6b blocks) and x2_box.pkl; x2_box.py imports calc/trackK/kengine.py.
cd "$(dirname "$0")"
LOCK=${COMPUTE_LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute.lock}
FORM=${FORM:-$HOME/opt/form/bin/form}
mkdir -p fw
run() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $1"; }
rm -f h1_loops.txt x1_box.txt
python3 -I h0_gen.py > h0_gen.out 2>&1 && echo "h0 ok (generate h1_loops.frm)"
$FORM -t fw h1_loops.frm > h1_loops.out 2>&1 && echo "h1 ok (Dirac traces of the VV, SS, SV chains; -> h1_loops.txt)"
run "python3 -I h2_ksw.py > h2_ksw.out 2>&1" && echo "h2 ok (KSW Higgs-sector counterterms vs BMHV - NDR; W mass shift)"
$FORM -t fw x1_box.frm > x1_box.out 2>&1 && echo "x1 ok (W-gamma box integrands with projections P1, P2; -> x1_box.txt)"
run "python3 -I x2_box.py > x2_box.out 2>&1" && echo "x2 ok (DR-IR hard box, general tau, a, c_gamma, xi_A vs LEFT classes)"
run "python3 -I d1_dimir.py > d1_dimir.out 2>&1" && echo "d1 ok (dimensional-IR beta/mu ratio)"
