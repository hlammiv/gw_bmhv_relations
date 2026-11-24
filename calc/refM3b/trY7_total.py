"""Referee: X3 (general xi) = FF + (1-xi)(FG+GF) + (1-xi)^2 GG from trY7_gen.py, plus X2, X1 (trY7_ct.py)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mypipe as M, sympy as sp
ep, xi = M.ep, M.xi
a = json.load(open(os.path.join(M.WORK, "X3_FF.json")))
b = json.load(open(os.path.join(M.WORK, "X3_FG_GF_GG.json")))
S = lambda s: sp.sympify(s)
X3 = sp.expand(S(a["FF"]) + (1 - xi) * (S(b["FG"]) + S(b["GF"])) + (1 - xi)**2 * S(b["GG"]))
ct = json.load(open(os.path.join(M.WORK, "ct_results.json")))
X2, X1 = S(ct["X2"]), S(ct["X1"])
print("FG - GF (not 0: canonical labelling breaks photon-label symmetry per ordering; only FG+GF is physical):", sp.simplify(S(b["FG"]) - S(b["GF"])))
for nm, X in (("X3", X3), ("X2", X2), ("X1", X1)):
    print(nm, ": poles", [sp.factor(X.coeff(ep, n)) for n in (-3, -2, -1)], " e^0:", sp.collect(X.coeff(ep, 0), xi))
T = sp.expand(X1 + X2 + X3)
print("K3[TrY^7] by order:", [sp.factor(T.coeff(ep, n)) for n in (-3, -2, -1, 0)])
