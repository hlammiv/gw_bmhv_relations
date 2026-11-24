"""
Referee M3: reading-point blobs at (k,-k,0), one and two loops, by a COVARIANT method
(no 4+hat splitting, no frame): the reading gamma5 = -(i/4!) E_{abcd} g^a g^b g^c g^d with a formal
d-dimensional antisymmetric E, d-dimensional traces, and the projector E_{mu nu rho tau} k^tau with
E E -> - generalized Kronecker delta in d dimensions.  This is exact for any slot prescription
because the integrand is d-covariant apart from the single E (see report, claim 1), so it also
tests the u-independence argument at two loops against the authors' u = 0 hat-split numbers.

Normalisation: f_L = P_L / ((d-1)(d-2)(d-3)), K_1 = N f_1 with N fixed by K_1(leg 3, e^0) = 4;
K_2 = -N f_2 (relative factor -a from Feynman rules, see report).
Photon: (i/D5)[g + (1-xi) r r / D5]  ->  F part: g^al ... g_al ; G part: rslash ... rslash / D5.
"""
import sys
import itertools
import time
sys.path.append('/home/hlamm/.local/lib/python3.12/site-packages')
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flint
import mpmath as mp
from ints import Ctx, taylor

CTX = flint.fmpq_mpoly_ctx.get(('d', 'D1', 'D2', 'D3', 'D4', 'D5'), 'lex')
d, D1, D2, D3, D4, D5 = CTX.gens()
ONE = CTX.from_dict({(0,)*6: 1})
ZERO = CTX.from_dict({})
H = flint.fmpq(1, 2)
BD = {(0, 0): -D1, (1, 1): -D2, (2, 2): -ONE, (0, 2): (-D1 - ONE + D3)*H,
      (1, 2): (-D2 - ONE + D4)*H, (0, 1): (D5 - D1 - D2)*H}
_dc = {}


def dot(u, v):
    key = (u, v) if u <= v else (v, u)
    if key in _dc:
        return _dc[key]
    s = ZERO
    for i in range(3):
        for j in range(3):
            if u[i] and v[j]:
                s += u[i]*v[j]*BD[(min(i, j), max(i, j))]
    _dc[key] = s
    return s


def canon(w):
    names = {}
    out = []
    for el in w:
        if el[0] == 'i':
            if el[1] not in names:
                names[el[1]] = len(names)
            out.append(('i', names[el[1]]))
        else:
            out.append(el)
    return tuple(out)


_memo = {}


def tr(w):
    """d-dim trace (tr 1 = 1) of a canonical word."""
    n = len(w)
    if n == 0:
        return ONE
    if n % 2:
        return ZERO
    if w in _memo:
        return _memo[w]
    f = w[0]
    tot = ZERO
    for j in range(1, n):
        sgn = 1 if j % 2 == 1 else -1
        g = w[j]
        rest = list(w[1:j] + w[j + 1:])
        if f[0] == 'v' and g[0] == 'v':
            c = dot(f[1], g[1])
            if c == 0:
                continue
            tot += sgn*c*tr(canon(rest))
        elif f[0] == 'v' and g[0] == 'i':
            k = rest.index(g)
            rest[k] = f
            tot += sgn*tr(canon(rest))
        elif f[0] == 'i' and g == f:
            tot += sgn*d*tr(canon(rest))
        else:   # f index, g vector or other index: replace partner of f by g
            k = rest.index(f)
            rest[k] = g
            tot += sgn*tr(canon(rest))
    _memo[w] = tot
    return tot


def vec_add(a, b, s=1):
    return tuple(x + s*y for x, y in zip(a, b))


K = (0, 0, 1)
ZV = (0, 0, 0)
MOM = {'E1': K, 'E2': (0, 0, -1), 'E3': ZV, 'Pa': (1, -1, 0), 'Pb': (-1, 1, 0)}


def lines(seq, L):
    """q_i (line after V_i in matrix order), q_n = L, q_{i-1} = q_i + p_i."""
    n = len(seq)
    q = [None]*n
    q[n - 1] = L
    for i in range(n - 1, 0, -1):
        q[i - 1] = vec_add(q[i], MOM[seq[i]])
    assert vec_add(q[0], MOM[seq[0]]) == q[n - 1]
    return q


def apply_sub(v, sub):
    a, b = sub
    return tuple(v[0]*a[i] + v[1]*b[i] + (v[2] if i == 2 else 0) for i in range(3))


FAM2 = {(1, 0, 0): 1, (0, 1, 0): 2, (1, 0, -1): 3, (0, 1, -1): 4, (1, -1, 0): 5}


def fam_index(v, fam):
    if v in fam:
        return fam[v]
    m = tuple(-x for x in v)
    return fam.get(m)


def find_sub(vecs, fam, loops):
    cands = []
    for c in (-1, 0, 1):
        for s in (1, -1):
            for lp in loops:
                base = [0, 0, 0]
                base[lp] = s
                base[2] = c
                cands.append(tuple(base))
    for a in cands:
        for b in (cands if loops == (0, 1) else [(0, 1, 0)]):
            if loops == (0, 1) and [i for i in (0, 1) if a[i]] == [i for i in (0, 1) if b[i]]:
                continue
            if all(fam_index(apply_sub(v, (a, b)), fam) for v in vecs):
                return (a, b)
    raise RuntimeError("no family map")


def diagrams(L):
    if L == 1:
        return [['E1', 'E2', 'E3'], ['E1', 'E3', 'E2']]
    out = []
    for p in itertools.permutations(['E2', 'E3', 'Pa', 'Pb']):
        s = ['E1'] + list(p)
        if s.index('Pa') < s.index('Pb'):
            out.append(s)
    return out


def perm_sign(p):
    s = 1
    p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


AS = [(perm_sign(p), [[('i', 'm1'), ('i', 'm2'), ('i', 'm3'), ('v', K)][x] for x in p])
      for p in itertools.permutations(range(4))]
VIDX = {'E1': ('i', 'm1'), 'E2': ('i', 'm2'), 'E3': ('i', 'm3')}


def slot_values(seq, part, L):
    """returns (list over slots s=0..2n-1 of numerator polys P_s, denominator indices)."""
    n = len(seq)
    q = lines(seq, (1, 0, 0))
    vecs = list(q) + ([MOM['Pa']] if L == 2 else [])
    if L == 2:
        sub = find_sub(vecs, FAM2, (0, 1))
        fam = FAM2
    else:
        sub = find_sub(vecs, {(1, 0, 0): 1, (1, 0, -1): 3}, (0,))
        fam = {(1, 0, 0): 1, (1, 0, -1): 3}
    qs = [apply_sub(v, sub) for v in q]
    r = apply_sub(MOM['Pa'], sub) if L == 2 else None
    den = [0]*5
    for v in qs:
        den[fam_index(v, fam) - 1] += 1
    els = []
    for i, v in enumerate(seq):
        if v in VIDX:
            els.append(VIDX[v])
        else:
            els.append(('i', 'al') if part == 'F' else ('v', r))
        els.append(('v', qs[i]))
    if L == 2:
        den[4] += 1 if part == 'F' else 2
    vals = []
    for s in range(2*n):
        sign = 1 if s % 2 == 1 else -1
        rot = els[s:] + els[:s]
        tot = ZERO
        for sg, A in AS:
            tot += sg*tr(canon(A + rot))
        vals.append(sign*tot)
    return vals, tuple(den)


def slots_for(presc, seq):
    n = len(seq)
    pos = {v: i for i, v in enumerate(seq)}
    after = lambda v: 2*pos[v] + 1
    before = lambda v: 2*pos[v]
    if presc.startswith('sym'):
        v = 'E' + presc[3]
        return [(H, after(v)), (H, before(v))]
    if presc.startswith('out'):
        v = 'E' + presc[3]
        p = pos[v]
        nxt, prv = seq[(p + 1) % n], seq[(p - 1) % n]
        if sorted([nxt, prv]) == ['Pa', 'Pb']:
            return [(H, after(nxt)), (H, before(prv))]
        return [(H, after(v)), (H, before(v))]
    if presc == 'int':
        q4 = flint.fmpq(1, 4)
        return [(q4, after('Pa')), (q4, before('Pa')), (q4, after('Pb')), (q4, before('Pb'))]
    raise ValueError(presc)


def collect(L, prescs, parts):
    """returns {(presc, part): {den-index-tuple: poly-in-d dict}} as list of (coeff poly, F index)."""
    acc = {(p, pt): {} for p in prescs for pt in parts}
    for seq in diagrams(L):
        for part in parts:
            vals, den = slot_values(seq, part, L)
            for p in prescs:
                if L == 1 and p in ('int',):
                    continue
                num = ZERO
                for w, s in slots_for(p, seq):
                    num += w*vals[s]
                for mono, c in num.to_dict().items():
                    pd, n1, n2, n3, n4, n5 = [int(x) for x in mono]
                    idx = tuple(den[i] - (n1, n2, n3, n4, n5)[i] for i in range(5))
                    key = idx
                    acc[(p, part)].setdefault(key, {})
                    acc[(p, part)][key][pd] = acc[(p, part)][key].get(pd, 0) + c
        _memo.clear()
    return acc


def evaluate(terms, L, z):
    c = Ctx(z)
    tot = mp.mpf(0)
    for idx, pol in terms.items():
        cd = sum(mp.mpf(int(v.p))/int(v.q)*c.d**int(pd) for pd, v in pol.items())
        if cd == 0:
            continue
        if L == 1:
            val = c.G((idx[0], 0), (idx[2], 0))
        else:
            val = c.F(idx)
        tot += cd*val
    return tot/((c.d - 1)*(c.d - 2)*(c.d - 3))


def series(terms, L, nlo=-2, nhi=2):
    co = taylor(lambda z: evaluate(terms, L, z), nlo, nhi)
    return {n: mp.re(v) for n, v in co.items()}


def ident(x):
    for basis, names in (([mp.mpf(1)], ['1']), ([mp.mpf(1), mp.zeta(3)], ['1', 'z3']),
                         ([mp.mpf(1), mp.zeta(3), mp.pi**2], ['1', 'z3', 'pi2']),
                         ([mp.mpf(1), mp.zeta(3), mp.pi**2, mp.pi**4, mp.zeta(5)], ['1', 'z3', 'pi2', 'pi4', 'z5'])):
        if abs(x) < mp.mpf(10)**-25:
            return '0'
        rel = mp.pslq([x] + basis, maxcoeff=10**6, maxsteps=10**5, tol=mp.mpf(10)**-25)
        if rel and rel[0]:
            return ' + '.join('(%s)%s' % (mp.mpf(-rel[i + 1])/rel[0] if (-rel[i+1]) % rel[0] else -rel[i + 1]//rel[0], nm)
                              for i, nm in enumerate(names) if rel[i + 1]) or '0'
    return mp.nstr(x, 20)


if __name__ == "__main__":
    t0 = time.time()
    one = collect(1, ['sym3', 'sym1', 'sym2'], ['F'])
    s1 = {p: series(one[(p, 'F')], 1, -1, 2) for p in ('sym3', 'sym1', 'sym2')}
    N = 4/s1['sym3'][0]
    print("one loop (normalised, K1 = N f1):")
    for p in ('sym3', 'sym1', 'sym2'):
        print("  %s:" % p, {n: ident(N*v) for n, v in s1[p].items()})
    print("  expected sym3: 4 + 8e + (16 - pi^2/3) e^2;  N =", mp.nstr(N, 15), " t=%.0fs" % (time.time() - t0))
    sys.stdout.flush()
    prescs = ['sym3', 'sym1', 'sym2', 'out3', 'out1', 'out2', 'int']
    two = collect(2, prescs, ['F', 'G'])
    print("two-loop terms collected, t=%.0fs" % (time.time() - t0))
    sys.stdout.flush()
    res = {}
    for p in prescs:
        for part in ('F', 'G'):
            sr = series(two[(p, part)], 2, -2, 1)
            res[(p, part)] = {n: -N*v for n, v in sr.items()}
            print("  %-5s %s:" % (p, part), {n: ident(v) for n, v in res[(p, part)].items()},
                  " t=%.0fs" % (time.time() - t0))
            sys.stdout.flush()
    for part in ('F', 'G'):
        bv = {n: (res[('sym3', part)][n] + res[('sym1', part)][n] + res[('sym2', part)][n])/3 for n in range(-2, 2)}
        bo = {n: (res[('out3', part)][n] + res[('out1', part)][n] + res[('out2', part)][n])/3 for n in range(-2, 2)}
        print("  Bose vertex %s:" % part, {n: ident(v) for n, v in bv.items()})
        print("  Bose outside %s:" % part, {n: ident(v) for n, v in bo.items()})
    print("time %.0fs" % (time.time() - t0))
