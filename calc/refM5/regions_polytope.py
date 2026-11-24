"""
refM5 item (b): region completeness by the Newton-polytope method (Pak-Smirnov, asy), independent of
calc/trackM5/regions.py (which enumerates momentum subgraphs).  For every one-loop and two-loop
ordering: Symanzik U, F from the line momenta (Euclidean), q -> t q, each monomial of U*F tagged
by the lowest power of t of its coefficient (each F monomial is a single 2-forest, coefficient = one
squared cut momentum, so no cancellations).  Regions = lower facets of the Newton polytope in
(alpha exponents, t exponent); region vector r: alpha_i ~ t^{r_i} (r_6 = 0 gauge, shifted so max r = 0).
A soft line (k^2 ~ q^2) has r = -2.  Any other value (e.g. -1: k^2 ~ p.q) would be a new kind of region.
Power of the region for Gamma (with numerators: soft fermion k-slash ~ q):  d L_s - n_f - 2 n_ph.
"""
import itertools
from fractions import Fraction
import numpy as np
import sympy as sp
from scipy.spatial import ConvexHull

t, a, s2 = sp.symbols('t a s2', positive=True)
PIN = {"E1": {"p": 1}, "E2": {"q": 1}, "E3": {"p": -1, "q": -1}, "Pa": {"l2": 1}, "Pb": {"l2": -1}}


def add(x, y):
    z = dict(x)
    for k, v in y.items():
        z[k] = z.get(k, 0) + v
    return {k: v for k, v in z.items() if v}


def orderings(L):
    if L == 1:
        return [["E1", "E2", "E3"], ["E1", "E3", "E2"]]
    out = []
    for perm in itertools.permutations(["E2", "E3", "Pa", "Pb"]):
        if perm.index("Pa") < perm.index("Pb"):
            out.append(["E1"] + list(perm))
    return out


def lines(seq):
    n = len(seq)
    k = {n: {"l1": 1}}
    for i in range(n, 1, -1):
        k[i - 1] = add(k[i], PIN[seq[i - 1]])
    assert add(k[1], PIN[seq[0]]) == k[n]
    L = [("f", k[i], (seq[i - 1], seq[i % n])) for i in range(1, n + 1)]
    if "Pa" in seq:
        L.append(("ph", {"l2": 1}, ("Pa", "Pb")))
    return L


def dot(u, v):
    """Euclidean dot of external combos: p.p = 1, p.q = t a, q.q = t^2 s2."""
    G = {("p", "p"): 1, ("p", "q"): t*a, ("q", "p"): t*a, ("q", "q"): t**2*s2}
    return sp.expand(sum(cu*cv*G[(x, y)] for x, cu in u.items() for y, cv in v.items()))


def UF(seq):
    Ls = lines(seq)
    loops = sorted({k for _, m, _ in Ls for k in m if k.startswith("l")})
    al = sp.symbols('x1:%d' % (len(Ls) + 1), positive=True)
    nL = len(loops)
    A = sp.zeros(nL, nL); B = [dict() for _ in range(nL)]; C = 0
    # sum al_i (sum_a c_ia l_a + e_i)^2 = l A l + 2 l.B + C
    for x, (_, m, _) in zip(al, Ls):
        c = [m.get(lp, 0) for lp in loops]
        e = {k: v for k, v in m.items() if not k.startswith("l")}
        for i in range(nL):
            for j in range(nL):
                A[i, j] += x*c[i]*c[j]
            if c[i]:
                B[i] = add(B[i], {k: x*c[i]*v for k, v in e.items()})
        C += x*dot(e, e)
    U = sp.expand(A.det())
    adj = A.adjugate()
    BAB = 0
    for i in range(nL):
        for j in range(nL):
            BAB += adj[i, j]*dot(B[i], B[j])
    F = sp.expand(U*C - BAB)
    return U, F, al, Ls


def tpow(c):
    c = sp.expand(c)
    pw = sp.Poly(c, t)
    degs = [m[0] for m in pw.monoms()]
    return min(degs)


def regions(seq):
    U, F, al, Ls = UF(seq)
    P = sp.Poly(sp.expand(U*F), *al)
    pts = []
    for mon, c in P.terms():
        pts.append(list(mon[:-1]) + [tpow(c)])
    pts = np.array(sorted(set(map(tuple, pts))), dtype=float)
    hull = ConvexHull(pts)
    regs = set()
    for eq in hull.equations:
        n, nt = eq[:-2], eq[-2]
        if nt < -1e-9:
            r = [Fraction(float(v/nt)).limit_denominator(12) for v in n] + [Fraction(0)]
            mx = max(r)
            regs.add(tuple(x - mx for x in r))
    return sorted(regs), Ls


def power(seq, r, Ls):
    soft = [i for i, x in enumerate(r) if x != 0]
    if not soft:
        return "hard q^0"
    vals = sorted(set(r))
    # loops of the soft lines in the reduced graph G/gamma: E - V + C
    hardv = {"E1", "E3"} | {v for i in range(len(Ls)) if i not in soft for v in Ls[i][2]}
    E = [tuple("H" if v in hardv else v for v in Ls[i][2]) for i in soft]   # hard subgraph contracted
    V = set(v for e in E for v in e)
    par = {v: v for v in V}

    def f(v):
        while par[v] != v:
            v = par[v]
        return v
    for x, y in E:
        par[f(x)] = f(y)
    Cc = len({f(v) for v in V})
    Lsft = len(E) - len(V) + Cc
    nf = sum(1 for i in soft if Ls[i][0] == "f")
    nph = len(soft) - nf
    names = ["%s-%s%s" % (Ls[i][2][0], Ls[i][2][1], "(ph)" if Ls[i][0] == "ph" else "") for i in soft]
    return "r-values %s soft lines %s: L_s=%d n_f=%d n_ph=%d -> q^(%d-%d eps)" % (
        [str(v) for v in vals], ",".join(names), Lsft, nf, nph, 4*Lsft - nf - 2*nph, 2*Lsft)


if __name__ == "__main__":
    allvals = set()
    for L in (1, 2):
        for seq in orderings(L):
            regs, Ls = regions(seq)
            print(" ".join(seq), "  (%d regions)" % len(regs))
            for r in regs:
                allvals |= set(r)
                print("    r =", [str(x) for x in r], " ", power(seq, r, Ls))
    print("all r-values that occur:", sorted(str(v) for v in allvals))
