"""
J13d driver.
usage: python3 -I runs13d.py count [CLASS...]          generate graph lists (cached in graphs/), census
       python3 -I runs13d.py write CLASS DIR [lo hi]   write FORM programs of CLASS into DIR (for lenore)
       python3 -I runs13d.py run CLASS [lo hi]         run locally (results cached in results/)
       python3 -I runs13d.py collect CLASS DIR         parse DIR/*.res into results/
CLASS: SE1, SE2 (gluon self-energy; projections T, L), L1, L2, L3 (lhs, J5 loop), R0, R1, R2
(rhs, <A K A>), QT (quark tree), PS (pure-singlet quark graphs), KQ (<psi K psibar> one loop)
(quark classes: projections P1, P2 of Larin's axial type).
Sub-classes of L3 by spec are listed by 'count'.
"""
import json
import os
import sys
import time

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen13d as G  # noqa: E402

GDIR = os.path.join(G.HERE, "graphs")
os.makedirs(GDIR, exist_ok=True)
cF, cA, ep, eta = sp.symbols("cF cA ep eta")


def specs_lhs(order, ext="gg"):
    """all vertex multisets of the J5-loop lhs at g^order (order = 2L)."""
    out = []
    for k in range(2, order + 1):
        for m in [0] + list(range(2, order + 1)):
            for nF in range(0, order // 2 + 1):
                for nH in range(0, order + 1):
                    nG = order - k - m - nH - 2 * nF
                    if nG < 0:
                        continue
                    if nH == 1:
                        continue
                    out.append({"ext": ext, "jloop": k, "yloop": m, "nG": nG, "nH": nH, "nF": nF})
    return out


def specs_gauge(order, ext, op=None):
    out = []
    for m in [0] + list(range(2, order + 1)):
        for nF in range(0, order // 2 + 1):
            for nH in range(0, order + 1):
                nG = order - m - nH - 2 * nF
                if nG < 0 or nH == 1:
                    continue
                s = {"ext": ext, "yloop": m, "nG": nG, "nH": nH, "nF": nF}
                if op:
                    s["op"] = op
                out.append(s)
    return out


def rhs_specs(L):
    o = 2 * L
    return specs_gauge(o, "gg", "K2") + (specs_gauge(o - 1, "gg", "K3") if o >= 1 else [])


CLASSES = {
    # name: (loops, colour degree base, specs, depth)
    "SE1": (1, specs_gauge(2, "se"), 4),
    "SE2": (2, specs_gauge(4, "se"), 4),
    "L1": (1, specs_lhs(2), 6),
    "L2": (2, specs_lhs(4), 6),
    "L3": (3, specs_lhs(6), 4),
    "R0": (0, [{"ext": "gg", "op": "K2", "yloop": 0, "nG": 0, "nH": 0, "nF": 0}], 6),
    "R1": (1, rhs_specs(1), 5),
    "R2": (2, rhs_specs(2), 4),
    "QT": (0, [{"ext": "qq", "line": 0, "jpos": 0}], 4),
    "PS": (2, [{"ext": "qq", "line": 2, "jloop": 2}], 4),
    "KQ": (1, [{"ext": "qq", "line": 2, "op": "K2"}], 5),
}
PROJ_G = {"PG": "e_(mu,mu1,mu2,nuP)*Q(nuP)"}
PROJ_SE = {"T": "d_(mu1,mu2)", "L": "Q(mu1)*Q(mu2)*PPINV"}
PROJ_Q = {"P1": "e_(mu,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1)", "P2": "Q(mu)*e_(Q,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1)*PPINV"}


def projs(cls):
    if cls.startswith("SE"):
        return PROJ_SE
    if cls in ("QT", "PS", "KQ"):
        return PROJ_Q
    return PROJ_G


def graphs(cls):
    f = os.path.join(GDIR, cls + ".json")
    if os.path.exists(f):
        return json.load(open(f))
    L, specs, depth = CLASSES[cls]
    out = []
    for s in specs:
        t = time.time()
        gs = G.enumerate_graphs(s)
        for g in gs:
            if G.has_nf(g) and cls in ():
                continue
            out.append(g)
        print("  gen", cls, s, len(gs), "graphs %.1fs" % (time.time() - t), flush=True)
    # colour; drop graphs with zero colour
    keep = []
    for g in out:
        deg = G.colour_deg(g, L)
        if "F1" in g["vt"]:
            f4s = [v for v in g["vt"] if g["vt"][v] == "F"]
            import itertools
            cs = [G.colour_poly(g, deg, dict(zip(f4s, ch))) for ch in itertools.product((1, 2, 3), repeat=len(f4s))]
            g["colour"] = [str(c) for c in cs]
            if all(c == 0 for c in cs):
                continue
        else:
            c = G.colour_poly(g, deg)
            g["colour"] = str(c)
            if c == 0:
                continue
        g["deg"] = deg
        keep.append(g)
    json.dump(keep, open(f, "w"))
    return keep


def tagof(cls, i, pn):
    return "%s_%04d_%s" % (cls, i, pn)


def write(cls, d, lo=0, hi=None):
    gs = graphs(cls)
    L, specs, depth = CLASSES[cls]
    hi = len(gs) - 1 if hi is None else hi
    os.makedirs(d, exist_ok=True)
    names = []
    for i in range(lo, hi + 1):
        for pn, pr in projs(cls).items():
            tag = tagof(cls, i, pn)
            if os.path.exists(os.path.join(G.RES, tag + ".json")):
                continue
            open(os.path.join(d, tag + ".frm"), "w").write(G.program(gs[i], tag, depth, gs[i]["deg"], pr))
            names.append(tag)
    return names


def store(cls, tag, txt):
    res = sp.expand(G.parse(txt))
    json.dump({"tag": tag, "res": str(res)}, open(os.path.join(G.RES, tag + ".json"), "w"))
    return res


def run(cls, lo=0, hi=None):
    gs = graphs(cls)
    L, specs, depth = CLASSES[cls]
    hi = len(gs) - 1 if hi is None else hi
    for i in range(lo, hi + 1):
        t = time.time()
        for pn, pr in projs(cls).items():
            tag = tagof(cls, i, pn)
            if os.path.exists(os.path.join(G.RES, tag + ".json")):
                continue
            txt = G.run_local(G.program(gs[i], tag, depth, gs[i]["deg"], pr), tag)
            store(cls, tag, txt)
        print(cls, i, specsum(gs[i]["spec"]), "%.1fs" % (time.time() - t), flush=True)


def collect(cls, d):
    n = 0
    for fn in sorted(os.listdir(d)):
        if fn.startswith(cls + "_") and fn.endswith(".res"):
            tag = fn[:-4]
            if not os.path.exists(os.path.join(G.RES, tag + ".json")):
                store(cls, tag, open(os.path.join(d, fn)).read())
                n += 1
    print("collected", n)


def result(cls, i, pn):
    f = os.path.join(G.RES, tagof(cls, i, pn) + ".json")
    if not os.path.exists(f):
        return None
    return sp.sympify(json.load(open(f))["res"], locals={s: sp.Symbol(s) for s in ("ep", "eta", "cF", "cA")})


def total(cls, pn=None, filt=None):
    gs = graphs(cls)
    pn = pn or list(projs(cls))[0]
    s, miss = 0, 0
    for i, g in enumerate(gs):
        if filt and not filt(g):
            continue
        r = result(cls, i, pn)
        if r is None:
            miss += 1
            continue
        s += (sp.Symbol("nf") if G.has_nf(g) else 1) * r
    return sp.expand(s), miss


def specsum(s):
    short = {"jloop": "J", "yloop": "Y", "nG": "G", "nH": "H", "nF": "F", "line": "l", "jpos": "p", "op": ""}
    return "".join("%s%s" % (short[k], v) for k, v in s.items() if k != "ext" and v)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "count":
        for cls in (sys.argv[2:] or CLASSES):
            gs = graphs(cls)
            by = {}
            for g in gs:
                by.setdefault(specsum(g["spec"]), []).append(g)
            print(cls, "kept graphs:", len(gs))
            for k, v in by.items():
                cs = {}
                for g in v:
                    c = str(g["colour"])
                    cs[c] = cs.get(c, 0) + 1
                print("   ", k, len(v), cs)
    elif cmd == "write":
        lo, hi = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, None)
        print(len(write(sys.argv[2], sys.argv[3], lo, hi)), "programs")
    elif cmd == "split":          # split CLASS DIRPREFIX NJOBS: round-robin programs into DIRPREFIX_00.. (lenore)
        cls, pre, nj = sys.argv[2], sys.argv[3], int(sys.argv[4])
        gs = graphs(cls)
        for j in range(nj):
            for i in range(j, len(gs), nj):
                write(cls, "%s_%02d" % (pre, j), i, i)
    elif cmd == "run":
        run(sys.argv[2], *(int(x) for x in sys.argv[3:5]))
    elif cmd == "collect":
        collect(sys.argv[2], sys.argv[3])
