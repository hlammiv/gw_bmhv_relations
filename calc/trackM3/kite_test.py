"""Tests of kite.F2x: (1) with c5 = 0 the own reduction (lowering identity, tower, nested
one-loop branch) must reproduce engine.F2 exactly; (2) closed-form check of a vanishing-line
integral with non-integer rung."""
import os, sys, itertools, random, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import kite
from kite import F2x, F2, vadd, FLD, e, G, vmul
random.seed(3)
t0 = time.time(); n = bad = 0
cases = [c for c in itertools.product([-1, 0, 1, 2, 3], repeat=4)]
random.shuffle(cases)
for a in cases[:90]:
    for n5 in (-1, 0, 1, 2, 3):
        x = F2x(*a, n5, 0, True); y = F2(*a, n5)
        dif = vadd(x, y, -1)
        n += 1
        if dif:
            bad += 1; print("FAIL", a, n5)
print("c5=0 reduction vs engine.F2: %d index sets, failures %d (%.0fs)" % (n, bad, time.time()-t0))
# closed form: F(0,1,1,1; 1+e) = G(1,1+e) G(1, 2+(1+e)-d/2)  with d/2 = 2-e
v = F2x(0, 1, 1, 1, 1, 1)
w = vmul(G(1, 0, 1, 1), G(1, 0, 1, 2))
print("F(0,1,1,1;1+e) closed form:", "ok" if not vadd(v, w, -1) else "FAIL")
