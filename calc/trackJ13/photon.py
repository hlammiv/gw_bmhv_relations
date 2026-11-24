"""
J13 (a): <A J5^mu(q=0) A> and <A K^mu(q=0) A> in QED (Larin's prescription), graphs and runs.
usage: python3 -I photon.py run CLASS     CLASS in L1 L2 L3a L3b L3c L3d R0 R2
"""
import itertools
import sys
import sympy as sp
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen import run  # noqa: E402

ep, eta = sp.symbols("ep eta")


def canon_pairs(seq):
    """True if internal-photon endpoint labels appear in canonical order (a before a', pairs by first
    appearance), so that each unlabelled graph appears once."""
    first = {}
    for i, s in enumerate(seq):
        if s[0] in "xy" and s not in first:
            first[s] = i
    # endpoints named like x0a/x0b
    pairs = sorted(set(s[:2] for s in first))
    for p in pairs:
        if first[p + "a"] > first[p + "b"]:
            return False
    order = sorted(pairs, key=lambda p: first[p + "a"])
    return order == sorted(pairs)


def graphs(cls):
    out = []
    if cls == "L1":
        for perm in itertools.permutations(["A1", "A2"]):
            seq = ["J"] + list(perm)
            out.append({"verts": {v: v if v in ("J", "A1", "A2") else "x" for v in seq},
                        "loops": [seq], "phot": []})
    elif cls in ("L2", "L3b"):
        for perm in itertools.permutations(["A1", "A2", "x0a", "x0b"]):
            seq = ["J"] + list(perm)
            if not canon_pairs(seq):
                continue
            V = {v: (v if v in ("J", "A1", "A2") else "x") for v in seq}
            if cls == "L2":
                out.append({"verts": V, "loops": [seq], "phot": [("x0a", "x0b")]})
            else:
                V.update({"y0a": "x", "y0b": "x"})
                out.append({"verts": V, "loops": [seq, ["y0a", "y0b"]],
                            "phot": [("x0a", "y0a"), ("y0b", "x0b")]})
    elif cls == "L3a":
        for perm in itertools.permutations(["A1", "A2", "x0a", "x0b", "x1a", "x1b"]):
            seq = ["J"] + list(perm)
            if not canon_pairs(seq):
                continue
            V = {v: (v if v in ("J", "A1", "A2") else "x") for v in seq}
            out.append({"verts": V, "loops": [seq], "phot": [("x0a", "x0b"), ("x1a", "x1b")]})
    elif cls == "L3c":
        for perm in itertools.permutations(["A2", "y0a", "y1a"]):
            l2 = ["A1"] + list(perm)
            V = {v: (v if v in ("J", "A1", "A2") else "x") for v in ["J", "x0a", "x1a"] + l2}
            out.append({"verts": V, "loops": [["J", "x0a", "x1a"], l2],
                        "phot": [("x0a", "y0a"), ("x1a", "y1a")]})
    elif cls == "L3d":   # Furry check: J-loop with one external photon and two internal photons
        for A, B in (("A1", "A2"), ("A2", "A1")):
            for perm in itertools.permutations([A, "x0a", "x1a"]):
                l1 = ["J"] + list(perm)
                for perm2 in itertools.permutations(["y0a", "y1a"]):
                    l2 = [B] + list(perm2)
                    V = {v: (v if v in ("J", "A1", "A2") else "x") for v in l1 + l2}
                    out.append({"verts": V, "loops": [l1, l2],
                                "phot": [("x0a", "y0a"), ("x1a", "y1a")], "sym": "(1/2)"})
    elif cls == "R0":
        out.append({"verts": {"K": "K", "A1": "A1", "A2": "A2"}, "ext": {}, "phot": []})
    elif cls == "R2":
        for perm in itertools.permutations(["A2", "y0", "y1"]):
            l = ["A1"] + list(perm)
            V = {v: (v if v in ("A1", "A2") else "x") for v in l}
            V["K"] = "K"
            out.append({"verts": V, "loops": [l], "phot": [("y0", "K"), ("K", "y1")],
                        "sym": "(1/2)"})
    return out


MSB = {"L1": 6, "L2": 6, "L3a": 6, "L3b": 6, "L3c": 6, "L3d": 6, "R0": 4, "R2": 6}


def total(cls, lo=0, hi=None, verbose=True):
    gs = graphs(cls)
    hi = len(gs) - 1 if hi is None else hi
    tot = 0
    for i in range(lo, hi + 1):
        r = run(gs[i], "%s_%02d" % (cls, i), msbar=MSB[cls], verbose=verbose)
        tot += r["PG"]
    return sp.expand(tot)


if __name__ == "__main__":
    if sys.argv[1] == "run":
        cls = sys.argv[2]
        lo = int(sys.argv[3]) if len(sys.argv) > 3 else 0
        hi = int(sys.argv[4]) if len(sys.argv) > 4 else None
        print(cls, len(graphs(cls)), "graphs")
        t = total(cls, lo, hi, verbose=False)
        print(cls, "total =", sp.collect(t, ep))
    elif sys.argv[1] == "count":
        for c in MSB:
            print(c, len(graphs(c)))


def variant(cls, typ):
    """same graphs with the J vertex replaced by typ (JR / JL)."""
    out = []
    for g in graphs(cls):
        g2 = dict(g)
        g2["verts"] = {v: (typ if t == "J" else t) for v, t in g["verts"].items()}
        out.append(g2)
    return out


def run_variant(cls, typ):
    tot = 0
    for i, g in enumerate(variant(cls, typ)):
        tot += run(g, "%s%s_%02d" % (cls, typ, i), msbar=MSB[cls])["PG"]
    return sp.expand(tot)


if __name__ == "__main__" and sys.argv[1] == "variant":
    print(sys.argv[2], sys.argv[3], sp.collect(run_variant(sys.argv[2], sys.argv[3]), ep))
