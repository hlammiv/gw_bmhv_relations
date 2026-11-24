#!/bin/sh
# Track J6b: broken-phase SM side of the beta-decay matching, BMHV minus NDR (about 2 min in total, < 1 GB, one thread).
# The two FORM steps take well under a second each and run unwrapped (as in calc/trackJ6/run_all.sh);
# the sympy steps are wrapped with the compute lock / nice / memory limit (shared machine).
cd "$(dirname "$0")"
LOCK=${COMPUTE_LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock}
FORM=${FORM:-$HOME/opt/form/bin/form}
mkdir -p fw
run() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $1"; }
$FORM -t fw c1_vertex.frm  > c1_vertex.out  2>&1 && echo "c1 ok (BMHV-NDR blocks: self-energy, abelian vertex, triangle conv/BF; common IR mass)"
$FORM -t fw c3_massive.frm > c3_massive.out 2>&1 && echo "c3 ok (same blocks with massive R_xi bosons, massless fermions: numerators)"
run "python3 -I c4_massive.py  > c4_massive.out  2>&1" && echo "c4 ok (massive blocks integrated: BMHV-NDR mass independent)"
run "python3 -I c2_assemble.py > c2_assemble.out 2>&1" && echo "c2 ok (SM broken phase assembly: S0-S3, BF / conventional, separate xi, KSW, LEFT same-line artefact)"
