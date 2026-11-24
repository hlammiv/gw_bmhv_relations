#!/bin/sh
# Referee round 2 for Track H. Uses the round-1 engine ../refH/ref_engine.wl. Requires wolframscript.
# c2 projections take 3-5 min each; at most 3 kernels in parallel (more gave license errors on this machine).
cd "$(dirname "$0")"
wolframscript -file c1_twopoint_check.wl > c1_twopoint_check.out 2>&1
wolframscript -file c3_selfenergy_xi.wl > c3_selfenergy_xi.out 2>&1
wolframscript -file c4_qed_zero_check.wl > c4_qed_zero_check.out 2>&1
for p in pppp g12pp ppg34; do wolframscript -file c2_fourphoton_proj.wl $p > c2_$p.log 2>&1 & done; wait
for p in g13pp g12g34 g13g24; do wolframscript -file c2_fourphoton_proj.wl $p > c2_$p.log 2>&1 & done; wait
wolframscript -file c2_fourphoton.wl > c2_fourphoton.out 2>&1
cat c1_twopoint_check.out c3_selfenergy_xi.out c4_qed_zero_check.out c2_fourphoton.out
