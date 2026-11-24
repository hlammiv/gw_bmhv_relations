"""Track J4e: bar-moment table for TWO loop momenta (own implementation, no import from other tracks).

Euclidean, external Q four-dimensional with Q.Q = 1.  Loop momenta k, l:  k = X_k Q + t_k, l = X_l Q + t_l, with
t in the N = d - 1 = 3 - 2 ep dimensional space orthogonal to Q.  The bar part of t is tbar = P t, P the rank-r
projector (r = 3) onto the four-dimensional directions orthogonal to Q.  By O(N) invariance of the integrals,
  E[ prod_m tbar_{a_m} . tbar_{b_m} ] = sum_{perfect matchings s of the 2n slots} c_{type(s v pi0)}(N, r) prod_s T,
T_ab = t_a.t_b, pi0 the matching that pairs slot 2m with 2m+1 (the m-th dot product), type = cycle type of the
union of two matchings.  The c's solve  sum_s c_{type(s v pi0)} N^{#cyc(s v q)} = r^{#cyc(q v pi0)}  for every q
(contract both sides with the matching q).
Checks (run as __main__):  (i) r = N gives E = prod T;  (ii) complement:  E_r[prod (T - that.that)] expanded with
the rank N - r table reproduces the rank r table (a non-trivial identity at every degree);  (iii) E[tbar^2] = 3T/N.
Output: FORM fill lines BM(n_kk, n_kl, n_ll) in symbols Tkk, Tkl, Tll with rat(num, den) coefficients in ep.
"""
import itertools, os, sys
from functools import lru_cache
import sympy as sp

ep = sp.Symbol('ep')
NN = sp.Symbol('NN'); RR = sp.Symbol('RR')


@lru_cache(None)
def matchings(n2):
    def rec(sl):
        if not sl:
            yield (); return
        a = sl[0]
        for i in range(1, len(sl)):
            for m in rec(sl[1:i] + sl[i + 1:]):
                yield ((a, sl[i]),) + m
    return tuple(rec(tuple(range(n2))))


def cyctype(m1, m2, n2):
    """cycle lengths (in edges/2) of the union of two perfect matchings."""
    a1 = [0]*n2; a2 = [0]*n2
    for x, y in m1: a1[x] = y; a1[y] = x
    for x, y in m2: a2[x] = y; a2[y] = x
    seen = [False]*n2; out = []
    for s in range(n2):
        if seen[s]: continue
        ln = 0; x = s
        while True:
            seen[x] = True; y = a1[x]; seen[y] = True; x = a2[y]; ln += 1
            if x == s: break
        out.append(ln)
    return tuple(sorted(out))


@lru_cache(None)
def coeffs(n, Nv=NN, Rv=RR):
    if n == 0:
        return {(): sp.Integer(1)}
    n2 = 2*n
    M = matchings(n2)
    pi0 = tuple((2*m, 2*m + 1) for m in range(n))
    typ = [cyctype(s, pi0, n2) for s in M]
    types = sorted(set(typ))
    rep = {t: M[typ.index(t)] for t in types}
    cs = sp.symbols('c0:%d' % len(types))
    eqs = []
    for t in types:
        q = rep[t]                       # contract with a representative q of each type (q v pi0 of type t)
        cnt = {}
        for s, ts in zip(M, typ):
            key = (ts, len(cyctype(s, q, n2)))
            cnt[key] = cnt.get(key, 0) + 1
        lhs = sum(c*Nv**nc*cs[types.index(ts)] for (ts, nc), c in cnt.items())
        eqs.append(sp.expand(lhs - Rv**len(t)))
    sol = sp.solve(eqs, cs, dict=True)[0]
    return {t: sp.factor(sol[cs[i]]) for i, t in enumerate(types)}


NAMES = [('k', 'k'), ('k', 'l'), ('l', 'l')]


def moment(ex, Nv=NN, Rv=RR):
    """E[tkk^a tkl^b tll^c] as dict {(e_kk, e_kl, e_ll): coefficient}."""
    mon = [nm for nm, e in zip(NAMES, ex) for _ in range(e)]
    n = len(mon); n2 = 2*n
    if n == 0: return {(0, 0, 0): sp.Integer(1)}
    c = coeffs(n, Nv, Rv)
    pi0 = tuple((2*m, 2*m + 1) for m in range(n))
    vec = [v for ab in mon for v in ab]
    acc = {}
    for s in matchings(n2):
        t = cyctype(s, pi0, n2)
        e = [0, 0, 0]
        for x, y in s:
            pr = tuple(sorted((vec[x], vec[y])))
            e[NAMES.index(pr)] += 1
        key = tuple(e)
        acc[key] = acc.get(key, 0) + c[t]
    return {k: sp.factor(v) for k, v in acc.items() if sp.simplify(v) != 0}


def table(maxdeg, fn):
    if os.path.exists(fn):
        return open(fn).read()
    L = ['CTable,sparse,BM(3);']
    for deg in range(maxdeg + 1):
        for ex in itertools.product(range(deg + 1), repeat=3):
            if sum(ex) != deg: continue
            mom = moment(ex, 3 - 2*ep, 3)
            terms = []
            for tk, cc in mom.items():
                num, den = sp.fraction(sp.factor(cc))
                tm = '*'.join('%s^%d' % (nm, e) for nm, e in zip(('Tkk', 'Tkl', 'Tll'), tk) if e) or '1'
                terms.append('rat(%s,%s)*%s' % (sp.expand(num), sp.expand(den), tm))
            L.append('Fill BM(%d,%d,%d) = %s;' % (ex + ('+'.join(terms).replace('**', '^'),)))
    txt = '\n'.join(L)
    open(fn, 'w').write(txt)
    return txt


def checks(maxdeg):
    T = dict(zip(NAMES, sp.symbols('Tkk Tkl Tll')))
    Ts = sp.symbols('Tkk Tkl Tll')
    ok = True
    for deg in range(1, maxdeg + 1):
        for ex in itertools.product(range(deg + 1), repeat=3):
            if sum(ex) != deg: continue
            mb = moment(ex)                                   # rank RR in NN
            Eb = sum(c*sp.Mul(*[t**e for t, e in zip(Ts, k)]) for k, c in mb.items())
            # (i) r = N
            e1 = sp.simplify(Eb.subs(RR, NN) - sp.Mul(*[t**e for t, e in zip(Ts, ex)]))
            # (ii) complement: tbar.tbar = T - that.that, hat moments of rank NN - RR
            sh = sp.symbols('s0:3')
            poly = sp.expand(sp.Mul(*[(Ts[i] - sh[i])**ex[i] for i in range(3)]))
            Ec = 0
            for mono, cc in sp.Poly(poly, *sh).terms():
                mh = moment(mono, NN, NN - RR)
                Ec += cc*sum(c*sp.Mul(*[t**e for t, e in zip(Ts, k)]) for k, c in mh.items())
            e2 = sp.simplify(sp.expand(Ec - Eb))
            if e1 != 0 or e2 != 0:
                ok = False
            print('deg', deg, ex, ' r=N check:', e1 == 0, ' complement check:', e2 == 0, flush=True)
    print('E[tbar_k^2] =', moment((1, 0, 0)), ' (expect RR*Tkk/NN)')
    return ok


if __name__ == '__main__':
    md = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    print('all checks passed:', checks(md))
