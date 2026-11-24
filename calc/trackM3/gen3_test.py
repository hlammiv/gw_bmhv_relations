"""Calibration/validation of gen3 (FORM+Forcer): L=1 triangle and L=2 blob at u=0 vs calc/trackM2."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import gen3, sympy as sp
L = int(sys.argv[1]) if len(sys.argv) > 1 else 1
ep = sp.Symbol('ep')
t0 = time.time()
tot = {}
parts = [()] if L == 1 else [("F",), ("G",)]
for i, o in enumerate(gen3.orderings(L)):
    r = gen3.run(L, o, parts, "L%d_%d" % (L, i), depth=L + 1)
    for pt, v in r.items():
        tot[pt] = tot.get(pt, 0) + v
for pt, v in tot.items():
    print(L, pt, sp.collect(sp.expand(v), ep))
print("time %.0fs" % (time.time() - t0))
