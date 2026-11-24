"""
Referee: genuine three-loop TrY^7 graphs, 90 orderings (own generation), Feynman part of both
photons (FF) -> X3 at xi = 1; optional parts via argv: FF FG GG (FG = one gauge part, GF by
symmetry is NOT assumed: both FG and GF are computed when 'G1' is requested).
K3 = C*FORM with the SAME C = 1/6 as at L = 1 (no L-dependent sign).
usage: python -I trY7_gen.py FF   [or FF,FG,GF,GG]
"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mypipe as M, sympy as sp
ep, xi = M.ep, M.xi
parts = [tuple(p) for p in (sys.argv[1] if len(sys.argv) > 1 else "FF").split(",")]
D = M.diagrams(3); assert len(D) == 90
tot = {p: 0 for p in parts}
t00 = time.time()
for i, s in enumerate(D):
    t0 = time.time()
    r = M.run(3, s, "g3_%s_%d" % ("".join("".join(p) for p in parts), i), 3, parts)
    for k, v in r.items(): tot[k] += v
    print(i, s, "%.0fs" % (time.time() - t0), flush=True)
for p in parts:
    v = sp.expand(tot[p] / 6)
    print("part", "".join(p), ":", {n: sp.nsimplify(v.coeff(ep, n)) for n in (-3, -2, -1, 0)}, flush=True)
json.dump({"".join(p): str(sp.expand(tot[p] / 6)) for p in parts}, open(os.path.join(M.WORK, "X3_%s.json" % "_".join("".join(p) for p in parts)), "w"))
print("total time %.0fs" % (time.time() - t00))
