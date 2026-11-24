#!/bin/bash
cd "$(dirname "$0")"
./run1.sh T_16 r3_rays.py T 16 0.1 0.01 0.001
./run1.sh B_6 r3_rays.py B 6 0.003 0.001
./run1.sh L_8 r3_rays.py L 8 0.01 0.003 0.001
./run1.sh norm_M12 r1_norm.py 12 M
