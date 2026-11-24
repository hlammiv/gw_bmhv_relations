"""L=1 calibration (C) and L=2 prediction (no sign fitted) with the referee pipeline."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mypipe as M, sympy as sp
ep = M.ep
for L in (1, 2, 3):
    print("L=%d diagrams:" % L, len(M.diagrams(L)))
t0 = time.time()
F1 = sum(M.run(1, s, "t1_%d" % i, 3, [()])[()] for i, s in enumerate(M.diagrams(1)))
F1 = sp.expand(F1); print("FORM_1 =", sp.collect(F1, ep))
C = sp.Rational(4, 3) / F1.coeff(ep, 0)
print("C =", C, "; K1 =", sp.collect(sp.expand(C * F1), ep), " expect 4/3 + 26/9 ep + (160/27 - 2 z2/3) ep^2")
tot = {("F",): 0, ("G",): 0}
for i, s in enumerate(M.diagrams(2)):
    r = M.run(2, s, "t2_%d" % i, 3, [("F",), ("G",)])
    for k, v in r.items(): tot[k] += v
print("D2 Feynman  =", sp.collect(sp.expand(C * tot[("F",)]), ep), "  expect 8/3 + ep(31/2-12 z3)")
print("D2 (1-xi)   =", sp.collect(sp.expand(C * tot[("G",)]), ep), "  expect 2/3 + 143/36 ep")
print("time %.0fs" % (time.time() - t0))
