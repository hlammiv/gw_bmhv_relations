"""
Track M6 (a1): regions of the small-q expansion (q -> 0 at fixed Euclidean p) of every graph class of
the three-loop AAA function (Tr Y^7, Tr Y^5 Tr Y^2, counterterm graphs) and of the three-loop
Y^2 TrY^5 fermion-photon vertex (F8), by brute force over all subsets of soft lines.

Criteria (as calc/trackM5/regions.py, which the two-loop polytope check confirmed):
  * hard subgraph gamma (the non-soft lines) contains E1 and E3, not E2;
  * gamma with E1 ~ E3 identified is connected and bridgeless;
  * the co-graph (gamma contracted to one vertex *) plus an external edge E2-* is biconnected and has
    no self-loops.
Power of the region in Gamma:  q^(w - 2 L_s eps),  w = 4 L_s - n_f - 2 n_g + sum of the numerator
degrees of two-point counterterm vertices outside gamma.  Output: every region of every graph,
and per class the list of distinct (w, L_s) and the minimal w of the non-hard regions.
Independent check: polytope3.py (Newton polytope of U*F).
Run:  python3 -I regions3.py > regions3.out
"""
import itertools
import json
import os
import sys
from collections import Counter, defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import graphs  # noqa: E402


def connected(verts, edges):
    verts = set(verts)
    if not verts:
        return True
    adj = {v: set() for v in verts}
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    st, seen = [next(iter(verts))], set()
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
    return all(connected(verts, edges[:k] + edges[k + 1:]) for k in range(len(edges)))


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


def regions(edges, deg):
    verts = sorted({v for _, a, b, _k in edges for v in (a, b)})
    out = []
    n = len(edges)
    for r in range(n + 1):
        for soft in itertools.combinations(range(n), r):
            if not soft:
                out.append(((), 0, 0))
                continue
            hard = [edges[k] for k in range(n) if k not in soft]
            sl = [edges[k] for k in soft]
            VH = {v for _, a, b, _k in hard for v in (a, b)}
            if "E1" not in VH or "E3" not in VH or "E2" in VH:
                continue
            # hard subgraph connected (before identification) and 1PI after E1 ~ E3
            if not connected(sorted(VH), [(a, b) for _, a, b, _k in hard]):
                continue
            idm = lambda v: "X" if v in ("E1", "E3") else v
            if not bridgeless(sorted({idm(v) for v in VH}), [(idm(a), idm(b)) for _, a, b, _k in hard]):
                continue
            cm = lambda v: "*" if v in VH else v
            cv = sorted({cm(v) for v in verts})
            ce = [(cm(a), cm(b)) for _, a, b, _k in sl] + [("E2", "*")]
            if not biconnected(cv, ce):
                continue
            Ls = len(sl) - (len(cv) - 1)
            nf = sum(1 for l in sl if l[3] == "f")
            ng = sum(1 for l in sl if l[3] == "g")
            dsoft = sum(d for v, d in deg.items() if v not in VH)
            w = 4*Ls - nf - 2*ng + dsoft
            # line-end counting identity of the note: w = 3/2 f_* + g_* - 1 (ends of soft lines at gamma)
            fst = sum((a in VH) + (b in VH) for _, a, b, k in sl if k == "f")
            gst = sum((a in VH) + (b in VH) for _, a, b, k in sl if k == "g")
            assert 2*w == 3*fst + 2*gst - 2, (soft, w, fst, gst)
            out.append((tuple(l[0] for l in sl), w, Ls))
    return out


def describe(edges, soft):
    lab = {l: (a, b, k) for l, a, b, k in edges}
    return ",".join("%s(%s-%s%s)" % (s, lab[s][0], lab[s][1], "" if lab[s][2] == "f" else ",ph") for s in soft)


if __name__ == "__main__":
    summary = {}
    allreg = {}
    for cname, gen in graphs.CLASSES.items():
        cnt = Counter()
        minw = None
        ngr = 0
        types = defaultdict(set)
        print("=" * 100)
        print("class", cname)
        for name, edges, deg in gen():
            ngr += 1
            regs = regions(edges, deg)
            allreg[name] = [[list(s), w, L] for s, w, L in regs]
            print(name, " (%d regions)" % len(regs))
            for soft, w, L in sorted(regs, key=lambda t: (t[1], t[2], t[0])):
                if not soft:
                    print("    hard  q^0")
                    continue
                print("    q^(%d-%d eps)  L_s=%d  soft: %s" % (w, 2*L, L, describe(edges, soft)))
                cnt[(w, L)] += 1
                minw = w if minw is None else min(minw, w)
        print("-- class %s: %d graphs; non-hard regions by (w, L_s): %s; minimal w = %s"
              % (cname, ngr, dict(sorted(cnt.items())), minw))
        summary[cname] = {"graphs": ngr, "regions": {"q^(%d-%deps)" % (w, 2*L): c for (w, L), c in sorted(cnt.items())},
                          "min_w": minw}
    print("=" * 100)
    print("SUMMARY (identity w = 3/2 f_* + g_* - 1 asserted for every region)")
    for c, s in summary.items():
        print(" ", c, s)
    json.dump(allreg, open(os.path.join(HERE, "regions3.json"), "w"), indent=0)
