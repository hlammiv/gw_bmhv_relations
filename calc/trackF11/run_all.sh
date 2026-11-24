#!/bin/bash
# Track F11: run all scripts.  Each script takes the shared batch lock by itself (run1.sh: one thread, nice, 2 GB cap,
# waits for >= 3000 MB available memory) and exits non-zero on failure.  Approximate one-thread times:
# v1 A 25 min, v1 B 45 min, v1 C 30 min, v2 T 3 min, v2 B 35 min, v4 4 min, v3 10 s.
cd "$(dirname "$0")"
F11_TAG=A ./run1.sh v1_box_k0 A 6 8 10
F11_TAG=B ./run1.sh v1_box_k0 B 6 8 10
# F11_TAG=C ./run1.sh v1_box_k0 C 6 8     # Z4: not completed (exceeds the budget); four bulk legs left open
F11_ONLY=1.0,2.0 F11_TAG=B_q2o12 ./run1.sh v1_box_k0 B 12
F11_TAG=T ./run1.sh v2_rays_U T
F11_TAG=B ./run1.sh v2_rays_U B
./run1.sh v4_rays_U2
./run1.sh v3_reisz
./run1.sh v6_tcut
