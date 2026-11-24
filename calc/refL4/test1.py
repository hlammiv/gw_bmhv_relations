import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from build import evaluate, ep, xi, L
from diagrams import se1, ext_insertions, rc_set
t0 = time.time()
for sc, bm in (("N", False), ("B", True)):
    s = evaluate(se1(), None, "SE", bm, 1)
    print(sc, "SE1", {k: sp.collect(v, [ep, L]) for k, v in s.items()})
    A = {}; B = {}
    for g in ext_insertions(se1()):
        x1 = evaluate(g, None, "V1", bm, 1); x2 = evaluate(g, None, "V2", bm, 1)
        dm1 = 3 if bm else 3 - 2 * ep; D = dm1 + 1
        for c in set(x1) | set(x2):
            a = sp.expand(sp.series((x1.get(c, 0) - x2.get(c, 0)) / dm1, ep, 0, 1).removeO())
            b = sp.expand(sp.series(x1.get(c, 0) - D * (x1.get(c, 0) - x2.get(c, 0)) / dm1, ep, 0, 1).removeO())
            A[c] = A.get(c, 0) + a; B[c] = B.get(c, 0) + b
    print(sc, "V1 A", {k: sp.collect(sp.expand(v), [ep, L]) for k, v in A.items()})
    print(sc, "V1 B", {k: sp.collect(sp.expand(v), [ep, L]) for k, v in B.items()})
    for kin in (1, 2):
        one, two = rc_set(kin)
        r = evaluate(one, None, "RC", bm, 1)
        print(sc, "RC1 kin", kin, {k: sp.collect(v, [ep, L]) for k, v in r.items()})
print("time", time.time() - t0)
