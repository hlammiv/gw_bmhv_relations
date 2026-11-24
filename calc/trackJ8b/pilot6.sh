#!/bin/bash
# eps variation of the g(0) extrapolation (referee J8b, revision 2): z = 0.1 and 1, grid (8,32), eps = 1e-5, 1e-6
# (eps = 1e-4 is pilot1/pilot3).  Differences at fixed grid isolate the eps error.
cd "$(dirname "$0")"
for z in 0.1 1.0; do for e in 1e-5 1e-6; do
python3 -I j8_run.py pilot/p_n0_z${z}_e${e}_P.json $z 0.0 cs 8 32 SE1,SE2,CR EE,cc P 1 1.0 bulkB 0 1e-7 $e
done; done
