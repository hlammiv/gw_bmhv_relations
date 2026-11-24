#!/bin/bash
# Track F10: run all scripts.  Each script takes the shared batch lock by itself (run1.sh), runs on one thread at low
# priority under a 2 GB cap, and exits non-zero on failure.  Approximate times (one thread): u0 8 min, u2 12 min,
# u3 20 min, u4 15 min, u1 A 35 min, u1 B 30 min.
cd "$(dirname "$0")"
./run1.sh u0_factors
./run1.sh u2_khat0
./run1.sh u3_internal
./run1.sh u4_lowdim
F10_TAG=A ./run1.sh u1_box_wi A 6 8
F10_TAG=B ./run1.sh u1_box_wi B 6 8
