#!/bin/bash
cd "$(dirname "$0")"
./run1.sh Z1_W10 r2_khat0.py Z1 10 W 1,1 0.5,1 2,1 1,0.4 1,2
./run1.sh Z2_W10 r2_khat0.py Z2 10 W 1,1 0.5,1 2,1 1,0.4 1,2
./run1.sh Z1_M8 r2_khat0.py Z1 8 M 1,1 2,1.5
./run1.sh Y3_M8 r2_khat0.py Y3 8 M 1,1 0.5,1.5 2,1
./run1.sh Y4_M8 r2_khat0.py Y4 8 M 1,1 2,1
