"""
Enumeration of the regions of the small-q expansion of Gamma(p, q, -p-q) (q at leg E2), by brute force
over all subsets of soft lines, for every ordering of the one- and two-loop graphs.

Large momentum p enters at E1 and leaves at E3.  A region = hard subgraph gamma (the non-soft lines):
  * gamma contains E1 and E3, not E2 (otherwise the co-graph has no scale);
  * gamma with E1 ~ E3 identified is connected and bridgeless (asymptotically irreducible);
  * the co-graph (gamma contracted to one vertex *) plus an external edge E2-* is biconnected and has
    no self-loops (otherwise it contains a scaleless sub-integral).
Power of the region in Gamma: q^(d L_s - n_f - 2 n_gamma), L_s = soft loops (fermion numerators ~ q).
Output: all regions with power <= 3 - (...)eps, and a check that the ones at power 2 are exactly
S1 (the two lines adjacent to E2) and S2 (everything but the E1-E3 line, two loops).
"""
import itertools
import sys
import os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gen5  # noqa: E402


def graph(seq):
    n = len(seq)
    lines = []
    for i in range(1, n + 1):
        lines.append(("S%d" % i, seq[i - 1], seq[i % n], "f"))
    if "Pa" in seq:
        lines.append(("ph", "Pa", "Pb", "g"))
    return lines


def connected(verts, edges):
    verts = set(verts)
    if not verts:
        return True
    adj = {v: set() for v in verts}
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    st = [next(iter(verts))]
    seen = set()
    while st:
        v = st.pop()
        if v in seen:
            continue
        seen.add(v)
        st.extend(adj[v] - seen)
    return seen == verts


def bridgeless(verts, edges):
    if not connected(verts, edges):
        return False
    for k in range(len(edges)):
        if not connected(verts, edges[:k] + edges[k + 1:]):
            return False
    return True


def biconnected(verts, edges):
    if any(a == b for a, b in edges):
        return False
    if not connected(verts, edges):
        return False
    if len(verts) <= 2:
        return len(edges) >= 2
    for v in verts:
        vs = [w for w in verts if w != v]
        es = [(a, b) for a, b in edges if v not in (a, b)]
        if not connected(vs, es):
            return False
    return True


def regions(seq):
    lines = graph(seq)
    verts = list(dict.fromkeys(seq))
    out = []
    for r in range(len(lines) + 1):
        for soft in itertools.combinations(range(len(lines)), r):
            hard = [lines[k] for k in range(len(lines)) if k not in soft]
            sl = [lines[k] for k in soft]
            if not soft:
                out.append(((), 0, 0))
                continue
            VH = set()
            for _, a, b, _t in hard:
                VH |= {a, b}
            if "E1" not in VH or "E3" not in VH or "E2" in VH:
                continue
            idm = lambda v: "X" if v in ("E1", "E3") else v
            hv = sorted({idm(v) for v in VH})
            he = [(idm(a), idm(b)) for _, a, b, _t in hard]
            if not bridgeless(hv, he):
                continue
            cm = lambda v: "*" if v in VH else v
            cv = sorted({cm(v) for v in verts})
            ce = [(cm(a), cm(b)) for _, a, b, _t in sl] + [("E2", "*")]
            if not biconnected(cv, ce):
                continue
            Ls = len(sl) - (len(cv) - 1)
            nf = sum(1 for l in sl if l[3] == "f")
            ng = sum(1 for l in sl if l[3] == "g")
            out.append((tuple(l[0] for l in sl), 4*Ls - nf - 2*ng, -2*Ls))
    return out


def classify(seq, soft):
    n = len(seq)
    i2 = seq.index("E2") + 1
    s1 = {"S%d" % i2, "S%d" % ((i2 - 2) % n + 1)}
    if set(soft) == s1:
        return "S1"
    R = gen5.route_S2(seq) if "Pa" in seq else None
    if R is not None and set(soft) == {"S%d" % i for i in R["soft"]} | {"ph"}:
        return "S2"
    return "other"


if __name__ == "__main__":
    ok = True
    for L in (1, 2):
        for seq in gen5.orderings(L):
            regs = regions(seq)
            s1 = gen5.route_S1(seq) is not None
            s2 = gen5.route_S2(seq) is not None if L == 2 else False
            print(" ".join(seq))
            found = set()
            for soft, a, b in sorted(regs, key=lambda t: (t[1], t[0])):
                if not soft:
                    print("    hard                 q^0")
                    continue
                c = classify(seq, soft)
                print("    soft %-22s q^(%d%+d eps)  %s" % (",".join(soft), a, b, c))
                if a <= 2:
                    found.add(c)
                    if c == "other":
                        ok = False
            want = {"S1"} if s1 else set()
            if s2:
                want.add("S2")
            if found != want:
                ok = False
                print("    MISMATCH with gen5 routing:", found, want)
    print("all power-2 regions are S1/S2 and match the gen5 routings:", ok)
