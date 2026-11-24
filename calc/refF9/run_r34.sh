#!/bin/bash
# referee runs r3, r4 (one thread, memory capped); call under the shared lock
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
python3 -I -u r4_tail.py 0.84557 5 64 wdir > r4_check_small.out 2>&1
python3 -I -u r4_tail.py 4 5 64 > r4_l4.out 2>&1
python3 -I -u r4_tail.py 8 5 64 > r4_l8.out 2>&1
python3 -I -u r4_tail.py 16 5 64 > r4_l16.out 2>&1
python3 -I -u r4_tail.py 8 6 96 > r4_l8_hi.out 2>&1
python3 -I -u r4_tail.py 32 5 80 > r4_l32.out 2>&1
python3 -I -u r3_softleg.py > r3_softleg.out 2>&1
