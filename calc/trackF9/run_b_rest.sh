#!/bin/bash
# Track F9 (b): remaining tail chunks, each under the shared lock (see run_all.sh for the full list)
cd "$(dirname "$0")"
for lam in 4 8 16; do ./run_chunk.sh b1_th60.out b1_tail.py $lam 60 EE,cc cp 5 64 64; done
for ds in h1 h2; do ./run_chunk.sh b1_th45_24cell.out b1_tail.py 8 45 EE,cc $ds 5 64 64; done
for lam in 8 16; do ./run_chunk.sh b1_th0_cc.out b1_tail.py $lam 0 cc cp 5 64 64; done
./run_chunk.sh b1_th45.out b1_tail.py 32 45 EE,cc cp 5 80 64
./run_chunk.sh b1_conv.out b1_tail.py 8 45 cc cp 6 96 96
./run_chunk.sh b1_conv.out b1_tail.py 8 45 cc cp 5 64 96
echo REST DONE >> b1_conv.out
# omega dependence of the tail (prediction: none at leading order): w = 0.2 (file name outside the b1_*.out glob of b2)
for lam in 8 16; do ./run_chunk.sh w02_tail.out b1_tail.py $lam 45 EE,cc cp 5 64 64 0.2; done
