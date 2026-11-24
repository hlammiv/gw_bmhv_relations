#!/bin/sh
# Track J6d: boxes and W self-energy of the beta/mu ratio, BMHV minus NDR (about 10 s of CPU in total, < 100 MB, one thread; the locked steps may wait for the shared lock).
# FORM steps take well under a second and run unwrapped (as in calc/trackJ6b); the sympy steps are wrapped with the
# compute lock / nice / memory limit (shared machine).
# a1_ratio.py reads calc/trackJ6b/c2_assemble.out and calc/trackJ6c/j2_assemble.out (run those tracks first if missing).
cd "$(dirname "$0")"
LOCK=${COMPUTE_LOCK:-/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock}
FORM=${FORM:-$HOME/opt/form/bin/form}
mkdir -p fw
run() { flock "$LOCK" timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $1"; }
rm -f b1_box.txt w1_self.txt
$FORM -t fw b1_box.frm  > b1_box.out  2>&1 && echo "b1 ok (W-gamma / W-Z box integrands, BMHV and NDR, projected; -> b1_box.txt)"
$FORM -t fw b3_proj.frm > b3_proj.out 2>&1 && echo "b3 ok (evanescent conventions of the projection: HV tau = 1, NDR a = -3/4)"
$FORM -t fw w1_self.frm > w1_self.out 2>&1 && echo "w1 ok (fermion-loop W self-energy integrands to O(p^2); -> w1_self.txt)"
run "python3 -I b2_box.py   > b2_box.out   2>&1" && echo "b2 ok (boxes: finiteness, BMHV - NDR = 0, NDR values and checks)"
run "python3 -I w2_self.py  > w2_self.out  2>&1" && echo "w2 ok (Pi_WW BMHV - NDR, KSW gauge-sector counterterm, t-b loop at p = 0)"
run "python3 -I a1_ratio.py > a1_ratio.out 2>&1" && echo "a1 ok (beta/mu ratio assembled with J6b/J6c vertices)"
