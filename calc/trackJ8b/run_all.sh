#!/bin/bash
# Track J8b: full local chain (one thread, 2 GB cap, shared lock).  About 3.5 h of CPU in total, mostly pilot1-5.
# Lenore production: ./j8_submit.sh (see the note, Sec. 7); collect with ./j8_fetch.sh, then the last line here.
cd "$(dirname "$0")"
L=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/compute2.lock
run() { flock $L timeout 3600 nice -n 19 bash -c "ulimit -v 2000000; OMP_NUM_THREADS=1 $*"; }
run python3 -I j8_transverse.py > j8_transverse.out 2>&1     # Lemma T vs Fock (exit 1 on failure)
python3 -I j8_traces.py > j8_traces.out 2>&1                   # FORM traces (seconds)
run python3 -I j8_oneloop.py > j8_oneloop.out 2>&1           # one loop, r(z), D_C
mkdir -p pilot
for p in pilot1 pilot2 pilot3 pilot4 pilot5 pilot6; do run ./$p.sh > pilot/$p.log 2>&1; done
python3 -I j8_assemble.py pilot lenore_results > j8_assemble.out 2>&1
