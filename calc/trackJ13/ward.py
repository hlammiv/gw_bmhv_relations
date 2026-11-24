"""Ward identity check of the open-line engine: Lambda_V^mu(p,p) vs d Sigma/dp_mu.
Sigma = pslash c (p^2)^(-L eps)  =>  Lambda_V = kappa c [gamma^mu - 2 L eps p^mu pslash/p^2]."""
import os, sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gen import run
import quark
from combine import trunc
ep, eta = sp.symbols("ep eta")
PS = {"S": "g_(LINE,Q)*PPINV"}
def mk(seq, ph):
    return {"verts": {v: "x" for v in seq}, "lines": [seq], "loops": [], "phot": ph,
            "ext": {seq[0]: "-Q", seq[-1]: "Q"}}
S1 = run(mk(["x0a", "x0b"], [("x0a", "x0b")]), "wS1", proj=PS, msbar=6)["S"]
S2 = sum(run(mk(s, [("x0a", "x0b"), ("x1a", "x1b")]), "wS2_%d" % i, proj=PS, msbar=6)["S"]
         for i, s in enumerate([["x0a", "x1a", "x0b", "x1b"], ["x0a", "x1a", "x1b", "x0b"]]))
_, tot = quark.run_cls("NS1", ops=("V",)); V1 = tot[("V", "P1")]
_, tot = quark.run_cls("NS2", ops=("V",)); V2 = tot[("V", "P1")]
# P1 of Lambda_V = kappa c [4D - 2 L eps * 4];  Tr[pslash Sigma]/p^2 = 4 c
for L, S, V in ((1, S1, V1), (2, S2, V2)):
    pred = trunc(sp.expand(S/4*(4*(4 - 2*ep) - 2*L*ep*4)), 1)
    r = trunc(sp.expand(V), 1)
    print("L=%d  V/pred:" % L, [sp.simplify(r.coeff(ep, k)/pred.coeff(ep, k)) if pred.coeff(ep, k) != 0 else (r.coeff(ep, k), 0) for k in (-2, -1, 0, 1)])
