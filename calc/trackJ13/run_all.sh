#!/bin/bash
# J13 runs (single process, nice 19, ulimit -v 2 GB, FORM 1 thread; wrap in the shared flock).
set -e
cd "$(dirname "$0")"
P="python3 -I"
for c in L1 L2 R0 R2 L3c L3d L3b L3a; do $P photon.py run $c; done > run_photon.log 2>&1
for v in JR JL; do $P photon.py variant L1 $v; $P photon.py variant L2 $v; done > run_variant.log 2>&1
for c in NS1 NS2 NSf PS; do $P quark.py run $c; done > run_quark.log 2>&1
$P combine.py > combine.out 2>&1
$P combine.py split > split.out 2>&1          # VP / LbL shares of Z_MS^s, Z_5^s
$P combine.py zns > zns.out 2>&1              # NS vertex, Gram form factors (general gauge)
$P zns_proj.py > zns_proj.out 2>&1            # NS vertex, single scalar projections (general gauge)
$P nsvar.py > nsvar.out 2>&1                  # NS vertex with the symmetric BMHV current
$P ward.py > ward.out 2>&1                    # vector Ward identity check of the open-line engine
