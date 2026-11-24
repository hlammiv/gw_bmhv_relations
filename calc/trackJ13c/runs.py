"""
J13c driver: graph classes, Forcer runs (cached in results/), class totals.
usage: python3 -I runs.py count                 graph counts / colour census (no Forcer)
       python3 -I runs.py run CLASS [lo hi]      run graphs lo..hi of CLASS
       python3 -I runs.py total CLASS            print the class total (all graphs must be done)
CLASS: SE1 (gluon self-energy, one loop; check), L1, L2, L3 (lhs, one quark loop = J5 loop),
       R0, R1 (rhs, <A K A>, no quark loop).
L3 keeps only graphs whose colour factor has a non-zero cF*cA or cF^2 coefficient (n_q >= 4 is necessary:
with <= 3 generators on the single quark trace the colour is T_F x pure C_A, see the note).
"""
import os
import sys
import time

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcdgen as Q  # noqa: E402

cF, cA, ep, eta = sp.symbols("cF cA ep eta")
CLASSES = {
    "SE1": (1, 0, [("se", 0, 2, 0, 0, "K2"), ("se", 0, 0, 2, 0, "K2"), ("se", 0, 0, 0, 1, "K2")]),
    "L1": (0, 0, [("lhs", 2, 0, 0, 0, "K2")]),
    "L2": (1, 0, [("lhs", 4, 0, 0, 0, "K2"), ("lhs", 3, 1, 0, 0, "K2"), ("lhs", 2, 2, 0, 0, "K2"),
                  ("lhs", 2, 0, 2, 0, "K2"), ("lhs", 2, 0, 0, 1, "K2")]),
    "L3": (2, 1, [("lhs", 6, 0, 0, 0, "K2"), ("lhs", 5, 1, 0, 0, "K2"), ("lhs", 4, 2, 0, 0, "K2"),
                  ("lhs", 4, 0, 2, 0, "K2"), ("lhs", 4, 0, 0, 1, "K2")]),
    "R0": (0, 0, [("rhs", 0, 0, 0, 0, "K2")]),
    "N0": (0, 0, [("ns", 0, 0, 0, 0, "K2")]),
    "N1": (1, 0, [("ns", 2, 0, 0, 0, "K2")]),
    "N2": (2, 0, [("ns", 4, 0, 0, 0, "K2"), ("ns", 3, 1, 0, 0, "K2"), ("ns", 2, 2, 0, 0, "K2"),
                  ("ns", 2, 0, 2, 0, "K2"), ("ns", 2, 0, 0, 1, "K2")]),
    "R1": (1, 0, [("rhs", 0, 2, 0, 0, "K2"), ("rhs", 0, 0, 0, 1, "K2"), ("rhs", 0, 1, 0, 0, "K3")]),
}
DEPTH = {"N0": 4, "N1": 5, "N2": 5, "SE1": 4, "L1": 6, "L2": 6, "L3": 4, "R0": 4, "R1": 5}   # Forcer gives eps^-(L-1) .. eps^(depth-L)
PROJ = {"SE1": {"T": "d_(mu1,mu2)", "L": "Q(mu1)*Q(mu2)"}}
# non-singlet vertex: Larin's scalar projections (trace with the gamma_mu gamma_5 analogue), J = A or V
NSPROJ = {"A": {"P1": "e_(mu,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1)", "P2": "Q(mu)*e_(Q,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1)*PPINV"},
          "V": {"P1": "g_(1,mu)", "P2": "Q(mu)*g_(1,Q)*PPINV"}}
for _c in ("N0", "N1", "N2"):
    PROJ[_c] = {o + k: v for o in NSPROJ for k, v in NSPROJ[o].items()}


def colour_of(g, deg):
    if "F1" in g["vt"]:
        return sum(Q.colour_poly(g, {"F1": s}, deg) for s in (1, 2, 3))  # census only
    return Q.colour_poly(g, None, deg)


_cache = {}


def graphs(cls):
    if cls in _cache:
        return _cache[cls]
    deg, filt, specs = CLASSES[cls]
    out = []
    for sp_ in specs:
        for g in Q.enumerate_graphs(*sp_):
            if filt:
                if "F1" in g["vt"]:
                    c = [Q.colour_poly(g, {"F1": s}, deg) for s in (1, 2, 3)]
                    keep = any(sp.expand(x).subs(cA, 0) != 0 or sp.expand(x).coeff(cF, 1).coeff(cA, 1) != 0 for x in c)
                else:
                    c = sp.expand(Q.colour_poly(g, None, deg))
                    keep = c.coeff(cF, 1).coeff(cA, 1) != 0 or c.coeff(cF, 2) != 0
                if not keep:
                    continue
            g["spec"] = list(sp_)
            out.append(g)
    _cache[cls] = out
    return out


def run(cls, lo=0, hi=None):
    gs = graphs(cls)
    deg = CLASSES[cls][0]
    hi = len(gs) - 1 if hi is None else hi
    for i in range(lo, hi + 1):
        t = time.time()
        for pn, pr in PROJ.get(cls, {"PG": "e_(mu,mu1,mu2,nuP)*Q(nuP)"}).items():
            tag = "%s_%03d" % (cls, i) + ("" if pn == "PG" else "_" + pn)
            g = dict(gs[i])
            if cls[0] == "N":
                g["op"] = pn[0]
            Q.run(g, tag, DEPTH[cls], deg, proj=pr)
        print(cls, i, gs[i]["spec"], "%.1fs" % (time.time() - t), flush=True)


def total(cls, proj="PG"):
    gs = graphs(cls)
    s = 0
    for i in range(len(gs)):
        tag = "%s_%03d" % (cls, i) + ("" if proj == "PG" else "_" + proj)
        f = os.path.join(Q.RES, tag + ".json")
        if not os.path.exists(f):
            return None
        s += Q.run(gs[i], tag, DEPTH[cls], CLASSES[cls][0])
    return sp.expand(s)


if __name__ == "__main__":
    if sys.argv[1] == "count":
        for cls, (deg, filt, specs) in CLASSES.items():
            print(cls, "kept graphs:", len(graphs(cls)))
            for sp_ in specs:
                gs = Q.enumerate_graphs(*sp_)
                cs = {}
                for g in gs:
                    c = str(colour_of(g, deg))
                    cs[c] = cs.get(c, 0) + 1
                print("   ", sp_, len(gs), "graphs; colour census", cs, flush=True)
    elif sys.argv[1] == "run":
        run(sys.argv[2], *(int(x) for x in sys.argv[3:5]))
    elif sys.argv[1] == "total":
        for pn in PROJ.get(sys.argv[2], {"PG": 0}):
            print(sys.argv[2], pn, "=", sp.collect(total(sys.argv[2], pn), [ep, cF, cA]))
