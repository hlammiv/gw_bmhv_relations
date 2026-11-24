#!/usr/bin/env python3
"""Track J4d, t4: truncation check.  Compares every cached xi = 1 group result of t3_y4t2.py computed with
NORD = 6 and NORD = 8 (fw/t3_xi1_N6.txt, fw/t3_xi1_N8.txt); the t2 chain is re-run in run_all.sh with both."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from t3_lib import ep, xi, Lp, gE, ZS, zred

LOC = {'ep': ep, 'xi': xi, 'L': Lp, 'gE': gE, **{z.name: z for z in ZS.values()}}
FW = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fw')
a = json.load(open(os.path.join(FW, 't3_xi1_N6.txt'))); b = json.load(open(os.path.join(FW, 't3_xi1_N8.txt')))
bad = 0; n = 0
for part in ('two', 'three'):
    for ra, rb in zip(a[part], b[part]):
        for k in ('x_rule', 'y_rule', 'x_dir', 'y_dir', 'x_lit'):
            if k in ra:
                n += 1
                d = sp.expand(zred(sp.sympify(ra[k], locals=LOC) - sp.sympify(rb[k], locals=LOC)))
                if d != 0: bad += 1; print('MISMATCH', part, ra['name'], k, d)
for part in ('ex2', 'ex3'):
    for k in a[part]:
        for i in (0, 1):
            n += 1
            d = sp.expand(zred(sp.sympify(a[part][k][i], locals=LOC) - sp.sympify(b[part][k][i], locals=LOC)))
            if d != 0: bad += 1; print('MISMATCH', part, k, i, d)
print('compared %d quantities at xi = 1, NORD 6 vs 8: %d differences' % (n, bad))
