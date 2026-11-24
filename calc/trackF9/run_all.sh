#!/bin/bash
# Track F9: two-loop remainders of theory B left open by Tracks F7/F8 (note: derivation/trackF/trackF_twoloop_remainders.tex).
# Every chunk runs on one thread, memory-capped at 2 GB, under the shared compute lock (run_chunk.sh), each < 1 h.
# CPU times (one core): f9_common (FORM traces) 2 s; a0 15 s; a1: layer orders 3+4 8 min, order 5 ~20 min,
# order 6 ~45 min; b1: ~1.5 min per direction and type at (g_in, n_tau, nT) = (5, 64, 64), i.e. ~12 min per
# (lam, theta) for EE+cc on a cross-polytope; c1 20 s; d1 ~15 min.
# Scripts exit non-zero on failure (a0, a1, b2, b3, c1, d1); b1 prints tables, which b2_analyze.py checks.
cd "$(dirname "$0")"
python3 -I f9_common.py > gen_form.out 2>&1 || { echo "FAIL FORM"; exit 1; }
./run_chunk.sh a0_transverse_long.out a0_transverse_long.py
# (a) xi part: orders stored in a1_xi_data.json; the last call prints the analysis of all stored orders
./run_chunk.sh a1_xi_layer34.out a1_xi.py layer 3 4
./run_chunk.sh a1_xi_layer5.out a1_xi.py layer 5
./run_chunk.sh a1_xi_duffy456.out a1_xi.py 4 5 6                        # Duffy rule, orders 4-6 (split into one chunk per order if a chunk would exceed 1 h)
./run_chunk.sh a1_xi_analysis_duffy.out a1_xi.py
./run_chunk.sh a1_xi_analysis_layer.out a1_xi.py layer
# (b) large-K tail, n-dependent part
./run_chunk.sh b1_check_th0_l8_hi.out b1_tail.py 8 0 EE cp 5 64 64        # control against refF9 r4_l8.out
for lam in 4 8 16; do ./run_chunk.sh b1_th45.out b1_tail.py $lam 45 EE,cc cp 5 64 64; done
./run_b_rest.sh
python3 -I b2_analyze.py > b2_analyze.out 2>&1 || echo "FAIL b2"
# absolute coefficient (one-loop triangle, F7 code) and omega = 0.2 tail
for lam in 8 16; do ./run_chunk.sh w02_tail.out b1_tail.py $lam 45 EE,cc cp 5 64 64 0.2; done
python3 -I b3_absolute.py > b3_absolute.out 2>&1 || echo "FAIL b3"
# (c), (d)
./run_chunk.sh c1_pole_levels.out c1_pole_levels.py
./run_chunk.sh d1_external.out d1_external.py
