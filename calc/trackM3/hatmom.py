"""
Exact hat moments for BMHV with a four-dimensional external k (u = 0).
Loop momenta l_i = x_i k + t_i, t_i in the N = d-1 dimensional space orthogonal to k; the hat
space is a rank r = N-3 = d-4 subspace of it.  For fixed transverse Gram T_ij = t_i.t_j the
average over orientations of a product of hat products h_ab = t_a.Phat.t_b is
  E[prod_m h_{a_m b_m}] = sum_{pairings s of the 2n slots} c_{type(s)}(N) prod_{(x,y) in s} T_{v(x) v(y)},
slot 2m carries a_m and 2m+1 carries b_m; type(s) = cycle type of s v pi0, pi0 = {(2m,2m+1)}.
The c's solve the O(N) Weingarten system  sum_t N^{loops(s v t)} c_{type(t)} = r^{loops(s v pi0)},
reduced by the hyperoctahedral symmetry to one unknown per partition of n.
(Valid with Minkowski products too: h and T flip sign together and the formula is homogeneous.)
"""
import itertools
from functools import lru_cache
import sympy as sp

Nsym = sp.Symbol('N')


def pairings(idx):
    if not idx:
        yield ()
        return
    f = idx[0]
    for j in range(1, len(idx)):
        rest = idx[1:j] + idx[j + 1:]
        for p in pairings(rest):
            yield ((f, idx[j]),) + p


def cycle_type(p1, p2, n2):
    """cycle type (sorted tuple of half-lengths) of the union of two pairings of n2 points."""
    adj = {i: [] for i in range(n2)}
    for a, b in p1:
        adj[a].append(b); adj[b].append(a)
    for a, b in p2:
        adj[a].append(b); adj[b].append(a)
    seen = set()
    out = []
    for s in range(n2):
        if s in seen:
            continue
        stack = [s]; cnt = 0
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x); cnt += 1
            stack.extend(adj[x])
        out.append(cnt//2)
    return tuple(sorted(out))


@lru_cache(maxsize=None)
def coeffs(n):
    """{type: c_type(N)} for products of n hat factors."""
    if n == 0:
        return {(): sp.Integer(1)}
    n2 = 2*n
    pi0 = tuple((2*m, 2*m + 1) for m in range(n))
    P = list(pairings(list(range(n2))))
    types = {}
    for p in P:
        types.setdefault(cycle_type(p, pi0, n2), []).append(p)
    tl = sorted(types)
    cs = sp.symbols('c0:%d' % len(tl))
    r = Nsym - 3
    eqs = []
    for t in tl:
        s = types[t][0]
        lhs = 0
        for t2 in tl:
            for q in types[t2]:
                lhs += Nsym**len(cycle_type(s, q, n2))*cs[tl.index(t2)]
        eqs.append(sp.expand(lhs) - r**len(t))
    sol = sp.solve(eqs, cs, dict=True)[0]
    return {t: sp.factor(sol[cs[i]]) for i, t in enumerate(tl)}


def moment(mon):
    """mon: list of pairs (a,b) of vector labels.  Returns {sorted tuple of T-pairs: coeff}."""
    n = len(mon)
    n2 = 2*n
    c = coeffs(n)
    pi0 = tuple((2*m, 2*m + 1) for m in range(n))
    vec = []
    for a, b in mon:
        vec += [a, b]
    out = {}
    for p in pairings(list(range(n2))):
        t = cycle_type(p, pi0, n2)
        key = tuple(sorted(tuple(sorted((vec[x], vec[y]))) for x, y in p))
        out[key] = out.get(key, 0) + c[t]
    return {k: sp.factor(v) for k, v in out.items() if v != 0}


if __name__ == "__main__":
    # check vs exact elementary results
    print("E[h11]   =", moment([(1, 1)]), "  expect (N-3)/N T11")
    print("E[h11^2] =", moment([(1, 1), (1, 1)]), "  expect (N-3)(N-1)/(N(N+2)) T11^2")
