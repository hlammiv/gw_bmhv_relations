"""
Track M6 (a2): region completeness by the Newton-polytope method (Pak-Smirnov / asy), independent of
the subgraph criteria of regions3.py.

Symanzik polynomials from the graph directly (no momentum routing):
  U = sum over spanning trees T of prod_{e not in T} x_e,
  F = sum over spanning 2-forests (T1, T2) of prod_{e not in T1 u T2} x_e * s(T1, T2),
  s = (sum of external momenta entering T1)^2 (Euclidean, all coefficients positive, no cancellation).
With external momenta p (in at E1), q (in at E2), -p-q (E3) and q -> t q at fixed p:
  cut separating E2 from {E1, E3}: s = t^2 q^2      -> t-weight 2;
  cut separating E1 from E3:       s = p^2, (p+q)^2 -> t-weight 0 (leading coefficient p^2 > 0);
  otherwise s = 0 (term absent).
Points (exponent vector of U*F, t-weight), one coordinate dropped (U*F is homogeneous).  Regions =
lower facets (outward normal with negative t component); region vector r_e (x_e ~ t^{r_e}, shifted so
max r = 0).  r_e = 0 hard, r_e = -2 soft (k^2 ~ q^2).  For each facet we also report whether its r
is in {0,-2}^N and whether the soft set equals one of the regions of regions3.py.
Run (heavy part: qhull in 8-9 dimensions):  python3 -I polytope3.py [class ...] > polytope3.out
"""
import itertools
import json
import os
import sys
import time
from fractions import Fraction
import numpy as np
from scipy.spatial import ConvexHull
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import graphs  # noqa: E402
import regions3  # noqa: E402


def components(verts, edges):
    par = {v: v for v in verts}

    def f(v):
        while par[v] != v:
            par[v] = par[par[v]]
            v = par[v]
        return v
    for a, b in edges:
        par[f(a)] = f(b)
    comp = {}
    for v in verts:
        comp.setdefault(f(v), set()).add(v)
    return list(comp.values())


def symanzik(edges):
    verts = sorted({v for _, a, b, _k in edges for v in (a, b)})
    V, E = len(verts), len(edges)
    L = E - V + 1
    U, F = [], []
    for T in itertools.combinations(range(E), V - 1):
        if len(components(verts, [edges[i][1:3] for i in T])) == 1:
            U.append(tuple(0 if i in T else 1 for i in range(E)))
    for T in itertools.combinations(range(E), V - 2):
        comps = components(verts, [edges[i][1:3] for i in T])
        if len(comps) != 2:
            continue
        c1 = comps[0]
        ext = [v in c1 for v in ("E1", "E2", "E3")]
        if ext[0] == ext[2] and ext[1] != ext[0]:
            w = 2
        elif ext[0] != ext[2]:
            w = 0
        else:
            continue
        F.append((tuple(0 if i in T else 1 for i in range(E)), w))
    return U, F, L


def facets_fast(edges, M=1.0e5):
    """Lower facets only: per exponent vector only the lowest t-weight is kept (as in facets), and one apex point (centroid, t = M) is added, which removes all upper facets of the hull
    and replaces them by cones over the silhouette (normal t-component > 0, discarded).  The lower
    facets of the original point set are unchanged."""
    U, F, L = symanzik(edges)
    pts = {}
    for u in U:
        for f, w in F:
            e = tuple(a + b for a, b in zip(u, f))
            pts[e] = min(w, pts.get(e, 99))
    P = np.array([list(e[:-1]) + [w] for e, w in pts.items()], dtype=float)
    apex = list(P[:, :-1].mean(axis=0)) + [M]
    hull = ConvexHull(np.vstack([P, apex]))
    regs = set()
    for eq in hull.equations:
        n, nt = eq[:-2], eq[-2]
        if nt < -1e-9:
            r = [Fraction(float(v / nt)).limit_denominator(24) for v in n] + [Fraction(0)]
            mx = max(r)
            regs.add(tuple(x - mx for x in r))
    return sorted(regs), len(P), len(hull.equations)


FAST = "--fast" in sys.argv
if FAST:
    sys.argv.remove("--fast")


def facets(edges):
    if FAST:
        return facets_fast(edges)
    U, F, L = symanzik(edges)
    pts = {}
    for u in U:
        for f, w in F:
            e = tuple(a + b for a, b in zip(u, f))
            pts[e] = min(w, pts.get(e, 99))
    P = np.array([list(e[:-1]) + [w] for e, w in pts.items()], dtype=float)
    hull = ConvexHull(P)
    regs = set()
    for eq in hull.equations:
        n, nt = eq[:-2], eq[-2]
        if nt < -1e-9:
            r = [Fraction(float(v / nt)).limit_denominator(24) for v in n] + [Fraction(0)]
            mx = max(r)
            regs.add(tuple(x - mx for x in r))
    return sorted(regs), len(P), len(hull.equations)


def canon(edges):
    """canonical form of the scalar graph (line kinds kept, E1 <-> E3 exchangeable, internal vertices
    unlabelled): graphs with the same key have identical U, F up to renaming of the x_e."""
    verts = sorted({v for _, a, b, _k in edges for v in (a, b)})
    internal = [v for v in verts if v not in ("E1", "E2", "E3")]
    best = None
    for perm in itertools.permutations(range(len(internal))):
        for sw in (False, True):
            mp = {v: "I%d" % perm[i] for i, v in enumerate(internal)}
            mp.update({"E1": "E3" if sw else "E1", "E3": "E1" if sw else "E3", "E2": "E2"})
            key = tuple(sorted((tuple(sorted((mp[a], mp[b]))), k) for _, a, b, k in edges))
            if best is None or key < best:
                best = key
    return best


CACHE = os.path.join(HERE, "polytope3_cache.json")


if __name__ == "__main__":
    want = sys.argv[1:] or list(graphs.CLASSES)
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    allok = True
    vals = set()
    for cname in want:
        nmatch = 0
        ngr = 0
        t0 = time.time()
        seen = {}
        seen_ok = {}
        for name, edges, deg in graphs.CLASSES[cname]():
            ngr += 1
            ck = canon(edges)
            if ck in seen:
                print("%-44s isomorphic (as a scalar graph) to %s" % (name, seen[ck]))
                nmatch += seen_ok[ck]
                continue
            seen[ck] = name
            if name in cache:
                regs = [tuple(Fraction(x) for x in r) for r in cache[name]["regs"]]
                npts, nfac = cache[name]["npts"], cache[name]["nfac"]
            else:
                regs, npts, nfac = facets(edges)
                cache[name] = {"regs": [[str(x) for x in r] for r in regs], "npts": npts, "nfac": nfac}
                json.dump(cache, open(CACHE, "w"))
            sub = regions3.regions(edges, deg)
            subsets = {frozenset(s) for s, w, Ls in sub}
            lab = [e[0] for e in edges]
            polsets = set()
            for r in regs:
                vals |= set(r)
                polsets.add(frozenset(lab[i] for i, x in enumerate(r) if x != 0))
            ok = polsets == subsets and all(x in (0, -2) for r in regs for x in r)
            nmatch += ok
            seen_ok[ck] = ok
            allok &= ok
            print("%-44s points %5d facets %7d lower %2d  subgraph regions %2d  match %s"
                  % (name, npts, nfac, len(regs), len(sub), ok), flush=True)
            if not ok:
                for r in regs:
                    print("     polytope r =", [str(x) for x in r])
                for s, w, Ls in sub:
                    print("     subgraph soft =", s)
        print("-- class %s: %d/%d graphs (%d scalar-graph classes computed): polytope regions = subgraph "
              "regions, all r in {0,-2}  (%.0fs)" % (cname, nmatch, ngr, len(seen), time.time() - t0), flush=True)
    print("all r-values that occur:", sorted(str(v) for v in vals))
    print("ALL MATCH:", allok)
