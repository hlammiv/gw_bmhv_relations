"""Track L10 (GG5): hat moments by orthogonal Weingarten calculus (own derivation; not the Wishart route of L5-L9).

Setting: external momentum p purely barred (phat = 0).  Loop momenta k1, k2; their components orthogonal to p,
x_i, live in a D' = d-1 dimensional space; the hat space is an m-dimensional subspace of it, khat_i = P x_i with
P the orthogonal projector.  The integrand (after all external hat vectors have been averaged) is a function of
the Gram matrix g_ij = x_i.x_j times a polynomial in h_ij = khat_i.khat_j.  The measure and that function are
O(D') invariant, so P may be averaged over all rank-m projectors:
    E[P_{a1 b1} ... P_{an bn}] = sum_sigma W(type sigma) delta_sigma        (sigma: pairings of the 2n slots)
type sigma = cycle type of (P-edges a_l-b_l) u (sigma-edges), a partition of n.  W follows from contracting with
every pairing tau:  sum_sigma W(sigma) D'^{loops(sigma u tau)} = m^{cycles(P u tau)}  (tr P^k = m).
m and D' are kept independent (exact rational functions); m is set to d-4 only at the very end of the analysis.
Writes hm.h: FORM id statements  HMf(a,b,c) [= k1h.k1h^a*k1h.k2h^b*k2h.k2h^c] = polynomial in g11,g12,g22 (coefficients polynomial
in mh times rat(.,.) in ep with D' = 3-2ep).
Self-tests: n = 1, 2 closed forms; Monte Carlo at integer (m, D')."""
import itertools, sys
import sympy as sp
from functools import lru_cache

m, Dp, ep = sp.symbols('m Dp ep')


def pairings(slots):
    if not slots:
        yield []
        return
    a = slots[0]
    for i in range(1, len(slots)):
        b = slots[i]
        rest = slots[1:i] + slots[i + 1:]
        for p in pairings(rest):
            yield [(a, b)] + p


def cycles(n, pa, pb):
    """number of loops of the union of two perfect matchings pa, pb on 2n points; returns list of loop sizes
    (number of pa-edges in each loop)"""
    ma, mb = {}, {}
    for x, y in pa:
        ma[x] = y; ma[y] = x
    for x, y in pb:
        mb[x] = y; mb[y] = x
    seen = set(); sizes = []
    for s in range(2 * n):
        if s in seen:
            continue
        cur = s; k = 0
        while True:
            seen.add(cur); nxt = ma[cur]; seen.add(nxt); k += 1
            cur = mb[nxt]
            if cur == s:
                break
        sizes.append(k)
    return sorted(sizes)


@lru_cache(None)
def weingarten(n):
    """dict type(partition tuple) -> W(m, Dp); slot 2l = a_l, 2l+1 = b_l"""
    Pst = [(2 * l, 2 * l + 1) for l in range(n)]
    allp = list(pairings(list(range(2 * n))))
    typ = [tuple(cycles(n, Pst, s)) for s in allp]
    types = sorted(set(typ))
    rep = {t: allp[typ.index(t)] for t in types}
    W = {t: sp.Symbol('W_%s' % '_'.join(map(str, t))) for t in types}
    eqs = []
    for tt in types:
        tau = rep[tt]
        lhs = 0
        for s, ts in zip(allp, typ):
            lhs += W[ts] * Dp ** len(cycles(n, s, tau))
        eqs.append(sp.Eq(lhs, m ** len(tt)))
    sol = sp.solve(eqs, list(W.values()), dict=True)[0]
    return {t: sp.factor(sol[W[t]]) for t in types}, allp, typ


def moment(a, b, c):
    """E[h11^a h12^b h22^c] as polynomial in g11, g12, g22"""
    n = a + b + c
    if n == 0:
        return sp.Integer(1)
    W, allp, typ = weingarten(n)
    vec = []           # vector label (1 or 2) at slots 2l, 2l+1
    for _ in range(a):
        vec += [1, 1]
    for _ in range(b):
        vec += [1, 2]
    for _ in range(c):
        vec += [2, 2]
    g = {(1, 1): sp.Symbol('g11'), (1, 2): sp.Symbol('g12'), (2, 1): sp.Symbol('g12'), (2, 2): sp.Symbol('g22')}
    tot = 0
    acc = {}
    for s, ts in zip(allp, typ):
        mon = 1
        for x, y in s:
            mon *= g[(vec[x], vec[y])]
        acc[(ts, mon)] = acc.get((ts, mon), 0) + 1
    for (ts, mon), cnt in acc.items():
        tot += cnt * W[ts] * mon
    return sp.expand(tot)


def selftest():
    W1, _, _ = weingarten(1)
    assert sp.simplify(list(W1.values())[0] - m / Dp) == 0
    W2, _, _ = weingarten(2)
    B = m * (Dp - m) / (Dp * (Dp - 1) * (Dp + 2))
    A = (m ** 2 / Dp - 2 * B) / Dp
    assert sp.simplify(W2[(1, 1)] - A) == 0 and sp.simplify(W2[(2,)] - B) == 0
    # Monte Carlo at integer m, Dp for degree 3 monomials
    import numpy as np
    rng = np.random.default_rng(1)
    for (mm, DD) in ((2, 5), (3, 6)):
        x1 = rng.normal(size=DD); x2 = rng.normal(size=DD)
        acc = {}
        N = 100000
        for _ in range(N):
            Q, _r = np.linalg.qr(rng.normal(size=(DD, mm)))
            h1 = Q.T @ x1; h2 = Q.T @ x2
            v = (h1 @ h1, h1 @ h2, h2 @ h2)
            for abc in ((3, 0, 0), (1, 1, 1), (0, 2, 1), (1, 2, 0)):
                acc[abc] = acc.get(abc, 0) + v[0] ** abc[0] * v[1] ** abc[1] * v[2] ** abc[2]
        sub = {m: mm, Dp: DD, sp.Symbol('g11'): x1 @ x1, sp.Symbol('g12'): x1 @ x2, sp.Symbol('g22'): x2 @ x2}
        for abc, s in acc.items():
            ex = float(moment(*abc).subs(sub))
            mc = s / N
            print('MC m=%d D=%d %s exact %.5f MC %.5f rel %.3f' % (mm, DD, abc, ex, mc, (mc - ex) / ex))
            assert abs(mc - ex) / abs(ex) < 0.03


def form_coeff(expr):
    """polynomial in m with coefficients rational in Dp -> FORM string with mh and rat(num,den) in ep"""
    expr = sp.together(sp.expand(expr))
    num, den = sp.fraction(sp.factor(expr))
    num = sp.expand(num.subs(Dp, 3 - 2 * ep))
    den = sp.expand(den.subs(Dp, 3 - 2 * ep))
    P = sp.Poly(num, m)
    out = []
    for (k,), cf in P.terms():
        cf = sp.expand(cf)
        n_, d_ = sp.fraction(sp.together(cf / den))
        out.append('mh^%d*rat(%s,%s)' % (k, str(sp.expand(n_)).replace('**', '^'),
                                          str(sp.expand(d_)).replace('**', '^')))
    return '(' + '+'.join(out) + ')' if out else '0'


def write_table(nmax, fn):
    g11, g12, g22 = sp.symbols('g11 g12 g22')
    lines = ['* hat moments E[h11^a h12^b h22^c | g], Weingarten, written by moments.py (nmax=%d)' % nmax]
    for n in range(nmax, -1, -1):
        for a in range(n + 1):
            for b in range(n - a + 1):
                c = n - a - b
                P = sp.Poly(moment(a, b, c), g11, g12, g22)
                rhs = []
                for (i, j, k), cf in P.terms():
                    rhs.append('%s*g11^%d*g12^%d*g22^%d' % (form_coeff(cf), i, j, k))
                lhs = 'HMf(%d,%d,%d)' % (a, b, c)
                lines.append('id %s = %s;' % (lhs, '+'.join(rhs)))
    open(fn, 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'test':
        selftest()
    else:
        nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
        write_table(nmax, 'hm.h')
        print('hm.h written, nmax', nmax)
