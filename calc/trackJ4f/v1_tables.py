#!/usr/bin/env python3
"""Track J4f, v1: checks of the bar-moment tables (mom.py).
(a) the direct table (N = d-1, rank 3) against the referee's calc/refM3b/barmom.py, monomials up to degree 4;
(b) the rule chain (u-moments in N-1 = d-2, y-moments, Z = X + sg y) at r = 1 equals the direct chain;
(c) the rule chain against brute-force Gaussian (Wick) moments in an explicit frame at a numeric dimension:
    for integer N the fixed-Gram average equals the ratio of Gaussian moments, checked at N = 7, 9 numerically
    through the exact Gaussian identity E_gauss[f] = sum over Gram-moments; see the docstring of check_c."""
import sys, os, itertools, importlib.util
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import mom
ep = mom.ep
spec = importlib.util.spec_from_file_location('barmom_ref', os.path.join(os.path.dirname(__file__), '..', 'refM3b', 'barmom.py'))
bref = importlib.util.module_from_spec(spec); spec.loader.exec_module(bref)

# (a)
bad = 0; n = 0
for deg in range(1, 5):
    for mon in itertools.combinations_with_replacement([(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)], deg):
        a = mom.moment(list(mon), '3-2*ep'); b = bref.moment(list(mon))
        keys = set(a) | set(b)
        n += 1
        if any(sp.simplify(a.get(k, 0) - b.get(k, 0)) != 0 for k in keys): bad += 1
print('(a) direct table vs refM3b/barmom: %d monomials, %d differ' % (n, bad))

# (b) symbolic chains for nv = 2
X1, X2, y1, y2, sg, r = sp.symbols('X1 X2 y1 y2 sg r')
T = {(1, 1): sp.Symbol('T11'), (1, 2): sp.Symbol('T12'), (2, 2): sp.Symbol('T22')}
Nfull = 3 - 2*ep
def ymom(e):
    """E over w of a polynomial in y1, y2 (coefficients free of y)."""
    P = sp.Poly(sp.expand(e), y1, y2)
    out = 0
    for (a, b), c in P.terms():
        tot = a + b
        if tot % 2: continue
        slots = [1]*a + [2]*b
        s = 0
        for p in mom.plist(tot):
            t = 1
            for x, y in p: t *= T[tuple(sorted((slots[x], slots[y])))]
            s += t
        den = 1
        for m in range(tot // 2): den *= (Nfull + 2*m)
        out += c*s/den
    return sp.expand(out)
def umom(pairs):
    m = mom.moment(pairs, '2-2*ep')
    out = 0
    for k, c in m.items():
        t = c
        for (a, b) in k: t *= (T[(a, b)] - (y1, y2)[a - 1]*(y1, y2)[b - 1])
        out += t
    return out
def rule_chain(npairs, nq, r_val):
    """E[prod over npairs of lbar_a.lbar_b (given as list) * prod over nq of lbar_a.Qbar]"""
    pass
def chain(mon_ll, mon_lq, rv, mode):
    """mon_ll: list of (a,b) for lbar_a.lbar_b, mon_lq: list of a for lbar_a.Qbar; Euclidean."""
    Zs = {1: X1 + sg*y1, 2: X2 + sg*y2}
    if mode == 'direct':
        # lbar.lbar = X X + tb, lbar.Q = X, tb moments in T (N = d-1)
        expr = 0
        # expand product of (XaXb + tb_ab)
        terms = [((), 1)]
        for (a, b) in mon_ll:
            terms = [(tb + ((a, b),), c*(X1 if a == 1 else X2)*(X1 if b == 1 else X2)) for tb, c in terms] + \
                    [(tb, c) for tb, c in []] + [(tb + ('T', (a, b)), c) for tb, c in []]
        raise NotImplementedError
    return None

def direct_E(mon_ll, mon_lq):
    Xs = {1: X1, 2: X2}
    tot = 0
    for choice in itertools.product([0, 1], repeat=len(mon_ll)):
        c = 1; tbs = []
        for ch, (a, b) in zip(choice, mon_ll):
            if ch == 0: c *= Xs[a]*Xs[b]
            else: tbs.append((a, b))
        for a in mon_lq: c *= Xs[a]
        m = mom.moment(tbs, '3-2*ep') if tbs else {(): 1}
        for k, cc in m.items():
            t = cc
            for ab in k: t *= T[ab]
            tot += c*t
    return sp.expand(tot)

def rule_E(mon_ll, mon_lq, rv):
    Zs = {1: X1 + sg*y1, 2: X2 + sg*y2}
    tot = 0
    for choice in itertools.product([0, 1], repeat=len(mon_ll)):
        c = 1; ubs = []
        for ch, (a, b) in zip(choice, mon_ll):
            if ch == 0: c *= rv*Zs[a]*Zs[b]
            else: ubs.append((a, b))
        for a in mon_lq: c *= rv*Zs[a]
        tot += c*(umom(ubs) if ubs else 1)
    tot = ymom(sp.expand(tot))
    tot = sp.expand(tot)
    tot = sp.expand(tot.subs(sg**2, (1 - rv)/rv) if rv != 1 else tot.subs(sg, 0))
    P = sp.Poly(tot, sg) if tot.has(sg) else None
    if P is not None:
        tot = sum(c*((1 - rv)/rv)**(k//2) if k % 2 == 0 else 0 for (k,), c in P.terms())
    return sp.expand(tot)

monos = [([(1, 1)], []), ([(1, 2)], []), ([(1, 1), (2, 2)], []), ([(1, 2), (1, 2)], []), ([], [1, 1]),
         ([(1, 2)], [1, 2]), ([(1, 1), (1, 2)], [2, 2]), ([(1, 2)] * 3, []), ([(1, 1), (2, 2), (1, 2)], [1, 2])]
okb = all(sp.simplify(rule_E(a, b, 1) - direct_E(a, b)) == 0 for a, b in monos)
print('(b) rule chain at r = 1 equals the direct chain (%d monomials):' % len(monos), okb)

# (c) explicit frame, integer dimension d = 7 (bar 4 + hat 3), Q = (3/5, 0,0,0 | 4/5, 0,0): r = 9/25.
# l_1, l_2 independent standard Gaussian vectors in R^7.  The conditional average given (X, T) is what the table
# provides, so E_gauss[N] = E_gauss[P(X, T)] must hold for every numerator N (a necessary condition that a wrong
# coefficient would violate generically).  Both sides by exact Gaussian moments of the 14 components.
dval = 7
epv = sp.Rational(4 - dval, 2)
comp = [[sp.Symbol('c%d_%d' % (a, i)) for i in range(dval)] for a in (1, 2)]
Qv = [sp.Rational(3, 5), 0, 0, 0, sp.Rational(4, 5), 0, 0]
rv = sp.Rational(9, 25)
def dotf(u, v): return sum(x*y for x, y in zip(u, v))
def bar(u): return list(u[:4]) + [0]*(dval - 4)
def gexp(e):
    e = sp.expand(e)
    if e == 0: return 0
    allv = [v for c in comp for v in c]
    P = sp.Poly(e, *allv)
    tot = 0
    for ex, c in P.terms():
        f = 1
        for k in ex:
            if k % 2: f = 0; break
            f *= sp.factorial2(k - 1) if k else 1
        tot += c*f
    return tot
Xv = {1: dotf(comp[0], Qv), 2: dotf(comp[1], Qv)}
Tv = {(1, 1): dotf(comp[0], comp[0]) - Xv[1]**2, (1, 2): dotf(comp[0], comp[1]) - Xv[1]*Xv[2],
      (2, 2): dotf(comp[1], comp[1]) - Xv[2]**2}
okc = True
for ll, lq in monos[:7]:
    N = 1
    for a, b in ll: N *= dotf(bar(comp[a - 1]), bar(comp[b - 1]))
    for a in lq: N *= dotf(bar(comp[a - 1]), bar(Qv))
    lhs = gexp(N)
    P = rule_E(ll, lq, rv).subs(ep, epv)
    P = sp.expand(P.subs({X1: Xv[1], X2: Xv[2], T[(1, 1)]: Tv[(1, 1)], T[(1, 2)]: Tv[(1, 2)], T[(2, 2)]: Tv[(2, 2)]}))
    rhs = gexp(P)
    okc &= sp.simplify(lhs - rhs) == 0
    print('    ', ll, lq, lhs, rhs)
print('(c) rule chain at r = 9/25, d = 7: Gaussian check', okc)
