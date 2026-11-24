#!/bin/bash
# Track F11: the runs added after the first pass (each under the shared lock via run1.sh, each < 1 h).
cd "$(dirname "$0")"
F11_TAG=T ./run1.sh v2_rays_U T
./run1.sh v4_rays_U2
F11_ONLY=1.0,2.0 F11_TAG=B_q2 ./run1.sh v1_box_k0 B 10 12
F11_ONLY=1.0,1.0 F11_TAG=C_p1 ./run1.sh v1_box_k0 C 6
