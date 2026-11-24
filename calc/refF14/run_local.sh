#!/bin/bash
# desktop runs (each under the shared lock via run1.sh: one thread, nice 19, 2 GB, memory wait)
cd "$(dirname "$0")"
./run1.sh "python3 -I z4.py pt G 0.3 1,1" > z4_G_h0.3.out 2>&1
for h in 0.4 0.3 0.25 0.2; do ./run1.sh "python3 -I z4.py pt Z4 $h 1,2" > z4_Z4_q2_h$h.out 2>&1; done
for h in 0.3 0.25 0.2; do ./run1.sh "python3 -I z4.py pt Z4 $h 1,1" > z4_Z4_q1_h$h.out 2>&1; done
./run1.sh "python3 -I z4.py pt Z4 0.3 2,1 0.5,1" > z4_Z4_w2w05_h0.3.out 2>&1
./run1.sh "UMIN=-14 python3 -I z4.py pt Z4 0.25 1,2" > z4_Z4_q2_h0.25_umin14.out 2>&1
./run1.sh "DU=0.1 python3 -I z4.py pt Z4 0.25 1,2" > z4_Z4_q2_h0.25_du0.1.out 2>&1
./run1.sh "python3 -I rays.py B3 0.3 0.01 0.003 0.001" > rays_B3_h0.3.out 2>&1
./run1.sh "python3 -I rays.py B4 0.3 0.01 0.001" > rays_B4_h0.3.out 2>&1
./run1.sh "python3 -I z4.py pt Z4 0.4 1,1" > z4_Z4_q1_h0.4.out 2>&1
./run1.sh "python3 -I z4.py spec Z4 0.3 1:-,2,-,- 3:0,-,-,-" > z4_Z4_spec_h0.3.out 2>&1
./run1.sh "python3 -I z4.py spec Z4 0.25 1:-,2,-,- 3:0,-,-,-" > z4_Z4_spec_h0.25.out 2>&1
./run1.sh "NOWI=0 python3 -I rays.py B1 0.3 0.01 0.001" > rays_B1_h0.3.out 2>&1
./run1.sh "python3 -I rays.py B3 0.25 0.01 0.001" > rays_B3_h0.25.out 2>&1
./run1.sh "MSET=M python3 -I z4.py pt Y4 0.3 1,1 0.5,1.5" > z4_Y4M_h0.3.out 2>&1
./run1.sh "MSET=M python3 -I z4.py pt Y4 0.25 0.5,1.5" > z4_Y4M_h0.25.out 2>&1
