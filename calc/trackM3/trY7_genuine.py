"""
Item 1b: genuine three-loop Tr Y^7 diagrams of the three-photon function at (k,-k,0), u = 0,
BMHV, general xi, with gen3.py (FORM + Forcer).  90 orderings x photon parts (F/G each photon).
K3 = (+1) * FORM/12 per the L = 1, 2 calibration (K_L = (-1)^(L-1) FORM/12).
Results per ordering are cached in form_work/L3_<i>.json (resumable).  Feynman/gauge weights:
FF 1, FG and GF (1-xi), GG (1-xi)^2.
"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import gen3, sympy as sp
ep, xi = sp.symbols('ep xi')
parts = [("F", "F"), ("F", "G"), ("G", "F"), ("G", "G")]
w = {("F", "F"): 1, ("F", "G"): 1 - xi, ("G", "F"): 1 - xi, ("G", "G"): (1 - xi)**2}
ords = gen3.orderings(3)
assert len(ords) == 90
only = [int(a) for a in sys.argv[1:]] if len(sys.argv) > 1 else range(len(ords))
for i in only:
    fn = os.path.join(gen3.WORK, "L3_%d.json" % i)
    if os.path.exists(fn):
        continue
    t0 = time.time()
    r = gen3.run(3, ords[i], parts, "L3_%d" % i, depth=3)
    json.dump({"".join(k): str(v) for k, v in r.items()}, open(fn, "w"))
    print(i, ords[i], "%.0fs" % (time.time() - t0), flush=True)
if len(sys.argv) == 1:
    tot = 0
    for i in range(len(ords)):
        d = json.load(open(os.path.join(gen3.WORK, "L3_%d.json" % i)))
        for k, v in d.items():
            tot += w[tuple(k)]*sp.sympify(v)
    K3 = sp.expand(tot/12)
    print("genuine three-loop Tr Y^7 graphs, X3 (coefficient of -a^3 e TrY^7 eps kbar, -k^2=1, u=0):")
    for n in (-3, -2, -1, 0):
        print("  ep^%d:" % n, sp.collect(sp.expand(K3.coeff(ep, n)), xi))
    json.dump(str(K3), open(os.path.join(gen3.WORK, "X3.json"), "w"))
