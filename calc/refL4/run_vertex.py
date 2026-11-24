"""refL4: two-loop fermion self-energy and psibar(p) G(0) psi(p) vertex, colours C2^2, C2CA, CA^2, general xi,
NDR (MS-bar) and BMHV (BM one-loop counterterms).  Usage: python3 run_vertex.py [N|B] [ymbar]
ymbar: pure-YM one-loop singular counterterms (gluon, three-gluon) taken 4-dimensional (test of convention).
Writes vertex_<sc>[_ymbar].pkl."""
import sys
import os
import time
import pickle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp
from build import evaluate, ep, xi, L
from diagrams import se1, SE2, ext_insertions, ct_insertions


def trunc(x):
    return sp.expand(sp.series(sp.expand(x), ep, 0, 1).removeO())


def vertex_AB(g, bm, deg):
    x1 = evaluate(g, None, "V1", bm, deg)
    x2 = evaluate(g, None, "V2", bm, deg)
    dm1 = 3 if bm else 3 - 2 * ep
    D = dm1 + 1
    out = {}
    for c in set(x1) | set(x2):
        a, b = x1.get(c, 0), x2.get(c, 0)
        out[c] = (trunc((a - b) / dm1), trunc(a - D * (a - b) / dm1))
    return out


def main():
    sc = sys.argv[1]
    ymbar = len(sys.argv) > 2 and sys.argv[2] == "ymbar"
    bm = sc == "B"
    t0 = time.time()
    res = dict(se={}, v={}, se1={}, v1={})
    # one loop (renormalised finite parts needed for the composition)
    res["se1"]["SE1"] = evaluate(se1(), None, "SE", bm, 1)
    for g in ext_insertions(se1()):
        res["v1"][g.name] = vertex_AB(g, bm, 1)
    # two-loop self-energy
    for f in SE2:
        g = f()
        res["se"][g.name] = evaluate(g, None, "SE", bm, 2)
        print("SE", g.name, "%.0fs" % (time.time() - t0), flush=True)
    for g in ct_insertions(se1(), sc, ymbar):
        res["se"][g.name] = evaluate(g, None, "SE", bm, 2)
    print("SE done %.0fs" % (time.time() - t0), flush=True)
    # two-loop vertex
    v1 = ext_insertions(se1())
    for g in v1:
        for h in ct_insertions(g, sc, ymbar):
            res["v"][h.name] = vertex_AB(h, bm, 2)
    print("vertex CT graphs done (%d) %.0fs" % (len(res["v"]), time.time() - t0), flush=True)
    for f in SE2:
        for g in ext_insertions(f()):
            t1 = time.time()
            res["v"][g.name] = vertex_AB(g, bm, 2)
            print("  V", g.name, "%.0fs (%.0fs)" % (time.time() - t1, time.time() - t0), flush=True)
    tag = sc + ("_ymbar" if ymbar else "")
    with open(os.path.join(HERE, "vertex_%s.pkl" % tag), "wb") as fh:
        pickle.dump({k: {n: {c: (v if not isinstance(v, tuple) else tuple(v)) for c, v in d.items()}
                         for n, d in res[k].items()} for k in res}, fh)
    print("total %.0fs, %d vertex graphs" % (time.time() - t0, len(res["v"])))


if __name__ == "__main__":
    main()
