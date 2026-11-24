"""O(n) average of hat monomials (kh.kh)^a (kh.lh)^b (lh.lh)^c, kh = P k_T, lh = P l_T, P a rank-m projector
in the n-dimensional space transverse to p (n = d-1, m = d-4).  Exact pairing (Brauer) solve.
Returns a polynomial in T11 = k_T^2, T12 = k_T.l_T, T22 = l_T^2 with coefficients rational in d."""
import functools
import itertools

import sympy as sp

D = sp.Symbol("dim")
T11, T12, T22 = sp.symbols("T11 T12 T22")


def matchings(slots):
    if not slots:
        yield ()
        return
    a = slots[0]
    for i in range(1, len(slots)):
        b = slots[i]
        rest = slots[1:i] + slots[i + 1:]
        for m in matchings(rest):
            yield ((a, b),) + m


def cycles(m1, m2, nslots):
    adj = {s: [] for s in range(nslots)}
    for a, b in m1 + m2:
        adj[a].append(b); adj[b].append(a)
    seen, c = set(), 0
    for s in range(nslots):
        if s in seen:
            continue
        c += 1
        stack = [s]
        while stack:
            u = stack.pop()
            if u in seen:
                continue
            seen.add(u)
            stack.extend(adj[u])
    return c


@functools.lru_cache(maxsize=None)
def average(a, b, c):
    if a == b == c == 0:
        return sp.Integer(1)
    kind, tau = [], []
    s = 0
    for _ in range(a):
        kind += ["x", "x"]; tau.append((s, s + 1)); s += 2
    for _ in range(b):
        kind += ["x", "y"]; tau.append((s, s + 1)); s += 2
    for _ in range(c):
        kind += ["y", "y"]; tau.append((s, s + 1)); s += 2
    ns = s
    M = list(matchings(list(range(ns))))
    n, m = D - 1, D - 4
    from sympy.polys.matrices import DomainMatrix
    from sympy import QQ
    Kf = QQ.frac_field(D)
    G = DomainMatrix([[Kf.from_sympy(n**cycles(M[i], M[j], ns)) for j in range(len(M))] for i in range(len(M))],
                     (len(M), len(M)), Kf)
    h = DomainMatrix([[Kf.from_sympy(m**cycles(tuple(tau), M[j], ns))] for j in range(len(M))], (len(M), 1), Kf)
    w = G.lu_solve(h).to_Matrix()
    gram = {("x", "x"): T11, ("x", "y"): T12, ("y", "x"): T12, ("y", "y"): T22}
    res = 0
    for j, mt in enumerate(M):
        bj = 1
        for u, v in mt:
            bj *= gram[(kind[u], kind[v])]
        res += sp.factor(w[j, 0])*bj
    return sp.expand(res)


if __name__ == "__main__":
    # tests: <kh^2> = m/n T11; <(kh^2)^2> = m(m+2)/(n(n+2)) T11^2; <kh.lh> = m/n T12
    n, m = D - 1, D - 4
    assert sp.simplify(average(1, 0, 0) - m/n*T11) == 0
    assert sp.simplify(average(2, 0, 0) - m*(m + 2)/(n*(n + 2))*T11**2) == 0
    assert sp.simplify(average(0, 1, 0) - m/n*T12) == 0
    # Monte-Carlo-free check at integer dims: n=5, m=2 average of (kh.lh)^2 vs exact formula from pairing
    print("avg(1,0,1) =", sp.factor(average(1, 0, 1)))
    print("avg(0,2,0) =", sp.factor(average(0, 2, 0)))
    print("ok")
