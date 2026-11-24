#!/bin/bash
# Referee calc for trackM_threeloop.tex. About 12 minutes, < 0.2 GB. python/sympy/numpy.
cd "$(dirname "$0")"
python3 ibp_check.py   > ibp_check.out 2>&1    # author's F2 engine: 6 IBP ids + symmetries + boundary, 120 index sets
python3 test_tri.py    > triangle.out 2>&1     # one-loop K(e,u), J(e,u) by Weingarten method
python3 test_vtx2.py   > vertex2loop.out 2>&1  # two-loop Y^2 TrY^3 vertex, own outer loop
rm -f blob2.txt; python3 -u threeloop_ref.py > threeloop_ref.out 2>&1   # blob + three-loop vertex
