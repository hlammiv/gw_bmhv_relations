#!/bin/bash
# validation of the compact dressed-line tensor (gen.dressed_line) against the explicit D X D ... chain (J5N_CHAIN=1):
# L2P (two loops, also checked against calc/trackL8 by check_dress.py) and NDR class A (old chain results kept in
# old_chain_*.pkl), then the speed of BMHV class A configuration 0
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 J5N_CHUNK=1
for s in B N; do python3 -I -u j5n.py GG $s L2P > log_GG${s}_L2P.txt 2>&1; done
python3 -I check_dress.py > check_dress.out 2>&1
( time python3 -I -u j5n.py GG N A ) > log_GGN_A.txt 2>&1
python3 -I -c "
import pickle, sympy as sp
for t in ('GGN_A','GGB_L2P','GGN_L2P'):
    a = {l: v for l, o, v in pickle.load(open('old_chain_%s.pkl' % t, 'rb'))}
    b = {l: v for l, o, v in pickle.load(open('res3_%s.pkl' % t, 'rb'))}
    for l in a:
        k = 'PT' if 'PT' in a[l] else None
        if k is None: continue
        if 'Gscheme' in str(a[l][k]): print(t, 'old result has GschemeConstants (skip)', l[-40:]); continue
        print(t, 'compact == chain:', sp.expand(a[l][k] - b[l][k]) == 0, l[-45:])
" > validate_compact.out 2>&1
( time python3 -I -u j5n.py GG B A 0:1 ) > log_GGB_A_0-1.txt 2>&1
