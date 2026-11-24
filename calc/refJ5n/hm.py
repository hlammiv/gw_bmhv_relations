"""Referee J5n: own hat-moment table for three loop momenta (own implementation).
For vectors u_1..u_3 in N = d-1 dims (components orthogonal to the 4-dim external Q) and a rotation-averaged
projector P of rank R = d-4 (the hatted subspace), E[prod (P u_a).(P u_b)] = sum over perfect matchings s of the
2n slots of W(s) prod_{(x,y) in s} T_{lab x, lab y}, T_ij = u_i.u_j = l_i.l_j - (l_i.Q)(l_j.Q).
W(s) depends on the cycle type of s u p0 (p0 = the pairing defining the monomial); the W's solve
   sum_s W(s) N^{cyc(s u t)} = R^{cyc(p0 u t)}   for every matching t   (contract the identity with delta_t).
Solved here once per degree on cycle-type classes.  Output: FORM id statements HM(n11,n12,n13,n22,n23,n33) = ...
"""
import sympy as sp, itertools, sys
from functools import lru_cache
ep = sp.Symbol('ep')
NN = 3 - 2 * ep
RR = -2 * ep
PAIRS = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]


def matchings(n2):
    def rec(items):
        if not items:
            yield ()
            return
        a = items[0]
        for i in range(1, len(items)):
            for m in rec(items[1:i] + items[i + 1:]):
                yield ((a, items[i]),) + m
    return list(rec(tuple(range(n2))))


def cycles(m1, m2, n2):
    """cycle type (sorted tuple of half-lengths) of the union of two perfect matchings"""
    p1 = {}; p2 = {}
    for a, b in m1: p1[a] = b; p1[b] = a
    for a, b in m2: p2[a] = b; p2[b] = a
    seen = set(); out = []
    for s in range(n2):
        if s in seen: continue
        x = s; ln = 0; use1 = True
        while True:
            seen.add(x)
            y = p1[x] if use1 else p2[x]
            seen.add(y)
            ln += 1 if use1 else 0
            x = y; use1 = not use1
            if x == s and use1: break
        out.append(ln)
    return tuple(sorted(out))


@lru_cache(maxsize=None)
def weights(n):
    n2 = 2 * n
    M = matchings(n2)
    p0 = tuple((2 * i, 2 * i + 1) for i in range(n))
    typ = [cycles(s, p0, n2) for s in M]
    classes = sorted(set(typ))
    W = sp.symbols('w0:%d' % len(classes))
    eqs = []
    for ct in classes:
        t = M[typ.index(ct)]
        lhs = 0
        cnt = {}
        for s, ts in zip(M, typ):
            k = len(cycles(s, t, n2))
            key = (classes.index(ts), k)
            cnt[key] = cnt.get(key, 0) + 1
        lhs = sum(c * W[ci] * NN ** k for (ci, k), c in cnt.items())
        eqs.append(sp.expand(lhs - RR ** len(cycles(p0, t, n2))))
    sol = sp.solve(eqs, W, dict=True)[0]
    Wd = {ct: sp.factor(sol[W[i]]) for i, ct in enumerate(classes)}
    den = sp.lcm([sp.fraction(v)[1] for v in Wd.values()])
    num = {ct: sp.Poly(sp.cancel(v * den), ep) for ct, v in Wd.items()}
    return M, p0, (num, sp.Poly(den, ep))


def moment(expo):
    """expo: tuple of 6 exponents for h11,h12,h13,h22,h23,h33"""
    labs = []
    for (i, j), e in zip(PAIRS, expo):
        labs += [(i, j)] * e
    n = len(labs)
    if n == 0:
        return {(0,) * 6: (sp.Integer(1), sp.Integer(1))}
    M, p0, (W, den) = weights(n)
    slot = []
    for i, j in labs:
        slot += [i, j]
    Ts = {}
    for s in M:
        ct = cycles(s, p0, 2 * n)
        key = tuple(sorted(tuple(sorted((slot[a], slot[b]))) for a, b in s))
        Ts.setdefault(key, {})
        Ts[key][ct] = Ts[key].get(ct, 0) + 1
    out = {}
    for key, cts in Ts.items():
        w = sum((W[ct] * c for ct, c in cts.items()), sp.Poly(0, ep))
        if w.is_zero: continue
        mon = tuple(sum(1 for ab in key if ab == pq) for pq in PAIRS)
        out[mon] = (w.as_expr(), den.as_expr())
    return out


def form_rat(c):
    num, den = sp.fraction(sp.factor(c))
    return 'rat(%s,%s)' % (sp.expand(num), sp.expand(den))


if __name__ == '__main__':
    deg = int(sys.argv[1])
    lines = []
    for tot in range(0, deg + 1):
        for expo in itertools.product(range(tot + 1), repeat=6):
            if sum(expo) != tot: continue
            m = moment(expo)
            rhs = '+'.join('rat(%s,%s)*%s' % (sp.expand(nu), sp.expand(de), '*'.join('T%d%d^%d' % (PAIRS[i] + (e,)) for i, e in enumerate(mon) if e) or '1')
                           for mon, (nu, de) in m.items()) or '0'
            lines.append(('id HM(%s) = %s;' % (','.join(map(str, expo)), rhs)).replace('**', '^'))
    open('hm%d.h' % deg, 'w').write('\n'.join(lines) + '\n')
    # checks: degree 1 and 2 single vector
    for n_ in (1, 2, 3):
        (mon, (nu, de)), = moment((n_, 0, 0, 0, 0, 0)).items()
        ex = sp.Mul(*[(RR + 2 * j) / (NN + 2 * j) for j in range(n_)])
        print('h11^%d check:' % n_, sp.simplify(nu / de - ex) == 0)
    print(len(lines), 'entries')
