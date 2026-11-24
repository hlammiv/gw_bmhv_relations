"""SC6: conditional moments of the barred projection Gram matrix (written from scratch).

Setting.  At external momentum p = pbar (purely 4-dimensional) each loop momentum is k_a = alpha_a p + x_a with
x_a in the D = d-1 dimensional complement of p.  That complement is B (+) H with B the 3-dim barred part
orthogonal to pbar and H the m = d-4 dim hatted space.  The integrand depends on the x_a through the full Gram
G_ab = x_a.x_b, through the barred Gram b_ab = x_a.P_B.x_b and through open hatted contractions.  By O(D)
invariance of the integration measure (the denominators only see G and alpha), polynomials in b may be replaced
by their average over a uniformly random r-dim subspace (r = 3) at fixed x:

    E[ prod_k b_{a_k c_k} | G ] = sum_{pairings tau of 2n slots} c(type(tau)) prod_{(i,j) in tau} G_{lab_i lab_j}

with c = M^{-1} w the O(D) Weingarten vector, M_{sigma tau} = D^{#cycles(sigma u tau)},
w_sigma = r^{#cycles(sigma u pi0)}, pi0 = {(0,1),(2,3),...}.  c is constant on the orbits of the stabiliser of
pi0, labelled by the cycle type of tau u pi0 (a partition of n), so only p(n) unknowns are solved for.

Open hatted contractions (x_a.v, v = phat or the auxiliary rhat, both in H) are averaged over O(m) at fixed hat
Gram h = G - b (rank 2 and rank 4 isotropic tensors, see form_hat_rules()).

Output: fw/sc6_bmom.h (FORM id statements, D = 3-2ep, r = 3), and a Monte-Carlo check at integer D (main).
"""
import itertools, os, sys
from fractions import Fraction as Fr
import sympy as sp

D, r = sp.symbols('D r')


def pairings(pts):
    pts = list(pts)
    if not pts:
        yield []
        return
    a = pts[0]
    for i in range(1, len(pts)):
        b = pts[i]
        rest = pts[1:i] + pts[i + 1:]
        for p in pairings(rest):
            yield [(a, b)] + p


def cycles(p1, p2, npts):
    """number of cycles of the union of two perfect matchings, and the cycle lengths (in edges of p1)"""
    m1 = {}
    m2 = {}
    for a, b in p1:
        m1[a] = b; m1[b] = a
    for a, b in p2:
        m2[a] = b; m2[b] = a
    seen = set()
    lens = []
    for s in range(npts):
        if s in seen:
            continue
        ln = 0
        x = s
        while True:
            seen.add(x)
            y = m1[x]
            seen.add(y)
            ln += 1
            x = m2[y]
            if x == s:
                break
        lens.append(ln)
    return len(lens), tuple(sorted(lens))


_cache = {}


def weingarten_vector(n, rval=None):
    """returns dict type -> c(type) (rational functions of D, and of r unless rval is given) and the list of
    pairings with their types"""
    key = (n, rval)
    if key in _cache:
        return _cache[key]
    from sympy.polys.matrices import DomainMatrix
    npts = 2 * n
    pi0 = [(2 * k, 2 * k + 1) for k in range(n)]
    P = list(pairings(range(npts)))
    typ = [cycles(pi0, t, npts)[1] for t in P]
    types = sorted(set(typ))
    rep = {t: P[typ.index(t)] for t in types}
    gens = (D,) if rval is not None else (D, r)
    K = sp.QQ.frac_field(*gens)
    nt = len(types)
    rows = []
    wv = []
    for i, t in enumerate(types):
        s = rep[t]
        cnt = {}
        for tau, tt in zip(P, typ):
            kk = (types.index(tt), cycles(s, tau, npts)[0])
            cnt[kk] = cnt.get(kk, 0) + 1
        row = [0] * nt
        for (j, e), c in cnt.items():
            row[j] += c * D ** e
        rows.append([K.from_sympy(sp.expand(x)) for x in row])
        rr = rval if rval is not None else r
        wv.append([K.from_sympy(sp.Integer(1) * rr ** cycles(pi0, s, npts)[0])])
    A = DomainMatrix(rows, (nt, nt), K)
    w = DomainMatrix(wv, (nt, 1), K)
    c = A.lu_solve(w)
    cd = {t: sp.factor(K.to_sympy(c[i, 0].element)) for i, t in enumerate(types)}
    _cache[key] = (cd, P, typ)
    return _cache[key]


def bmoment(labels, rval=None):
    """labels: list of n pairs (a,c), a,c in {1,2}.  Returns sympy polynomial in G11, G12, G22."""
    n = len(labels)
    G = {(1, 1): sp.Symbol('G11'), (1, 2): sp.Symbol('G12'), (2, 1): sp.Symbol('G12'), (2, 2): sp.Symbol('G22')}
    if n == 0:
        return sp.Integer(1)
    cd, P, typ = weingarten_vector(n, rval)
    lab = []
    for a, c in labels:
        lab += [a, c]
    acc = {}
    for tau, tt in zip(P, typ):
        mono = [0, 0, 0]
        for i, j in tau:
            key = tuple(sorted((lab[i], lab[j])))
            mono[{(1, 1): 0, (1, 2): 1, (2, 2): 2}[key]] += 1
        k = (tt, tuple(mono))
        acc[k] = acc.get(k, 0) + 1
    out = 0
    for (tt, mono), cnt in acc.items():
        out += cnt * cd[tt] * G[(1, 1)] ** mono[0] * G[(1, 2)] ** mono[1] * G[(2, 2)] ** mono[2]
    return out


def table(maxdeg):
    """hm(i,j,k) := E[b11^i b12^j b22^k | G] for i+j+k <= maxdeg, at r = 3, D = 3 - 2 ep"""
    ep = sp.Symbol('ep')
    tab = {}
    for deg in range(maxdeg + 1):
        for i in range(deg + 1):
            for j in range(deg + 1 - i):
                k = deg - i - j
                labels = [(1, 1)] * i + [(1, 2)] * j + [(2, 2)] * k
                v = bmoment(labels, 3).subs({D: 3 - 2 * ep})
                tab[(i, j, k)] = sp.expand(v)
    return tab


def form_table(maxdeg, path):
    ep = sp.Symbol('ep')
    G11, G12, G22 = sp.symbols('G11 G12 G22')
    lines = []
    for (i, j, k), v in sorted(table(maxdeg).items()):
        P = sp.Poly(v, G11, G12, G22)
        terms = []
        for e, co in P.terms():
            num, den = sp.fraction(sp.factor(sp.cancel(co)))
            mono = '*'.join(x for x in ['GKK^%d' % e[0] if e[0] else '', 'GKL^%d' % e[1] if e[1] else '',
                                        'GLL^%d' % e[2] if e[2] else ''] if x) or '1'
            terms.append('+rat(%s,%s)*%s' % (str(sp.expand(num)).replace('**', '^'),
                                             str(sp.expand(den)).replace('**', '^'), mono))
        lines.append('id bm(%d,%d,%d) = %s;' % (i, j, k, ''.join(terms) if terms else '0'))
    open(path, 'w').write('\n'.join(lines) + '\n')


def mc_check(nsamp=200000, Dn=7, seed=1):
    """Monte-Carlo check at integer D (r = 3): random 3-dim subspace, fixed x_1, x_2."""
    import numpy as np
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(2, Dn))
    Gm = x @ x.T
    acc = {}
    tests = [(2, 0, 0), (1, 1, 0), (0, 2, 1), (1, 1, 1), (2, 1, 1), (0, 3, 1), (2, 2, 0), (1, 2, 2)]
    vals = {t: 0.0 for t in tests}
    for _ in range(nsamp // 1000):
        A = rng.normal(size=(1000, Dn, 3))
        Q, _ = np.linalg.qr(A)
        y = np.einsum('ad,sdr->sar', x, Q)       # projections onto the random subspace
        b = np.einsum('sar,scr->sac', y, y)
        for t in tests:
            vals[t] += np.sum(b[:, 0, 0] ** t[0] * b[:, 0, 1] ** t[1] * b[:, 1, 1] ** t[2])
    out = []
    G11, G12, G22 = sp.symbols('G11 G12 G22')
    for t in tests:
        labels = [(1, 1)] * t[0] + [(1, 2)] * t[1] + [(2, 2)] * t[2]
        ex = float(bmoment(labels, 3).subs({D: Dn, G11: Gm[0, 0], G12: Gm[0, 1], G22: Gm[1, 1]}))
        mc = vals[t] / nsamp
        out.append((t, ex, mc, abs(mc / ex - 1)))
    return out


if __name__ == '__main__':
    # exact checks
    print('n=1 type vector:', weingarten_vector(1)[0])
    print('n=2 type vector:', weingarten_vector(2)[0])
    G11 = sp.Symbol('G11')
    # E[b11^n] for one vector: b11/G11 ~ Beta(r/2, (D-r)/2): E = prod_{j<n} (r+2j)/(D+2j)
    for n in range(1, 5):
        ex = sp.factor(bmoment([(1, 1)] * n) / G11 ** n)
        beta = sp.factor(sp.prod([(r + 2 * j) / (D + 2 * j) for j in range(n)]))
        print('E[b11^%d]/G11^%d =' % (n, n), ex, ' Beta check:', sp.simplify(ex - beta) == 0)
    # r = D: b = G exactly
    for lab in ([(1, 2), (1, 2), (2, 2)], [(1, 1), (1, 2), (2, 2), (1, 2)]):
        v = bmoment(lab)
        G11, G12, G22 = sp.symbols('G11 G12 G22')
        tgt = 1
        for a, c in lab:
            tgt *= {(1, 1): G11, (1, 2): G12, (2, 2): G22}[(a, c)]
        print('r = D reproduces b = G for', lab, ':', sp.simplify(v.subs(r, D) - tgt) == 0)
    print('Monte-Carlo check (D = 7, r = 3), relative deviations:')
    for t, ex, mc, dev in mc_check():
        print('  b11^%d b12^%d b22^%d: exact %.6g  MC %.6g  rel.dev %.2e' % (t + (ex, mc, dev)))
    os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fw'), exist_ok=True)
    mx = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    form_table(mx, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fw', 'sc6_bmom.h'))
    print('wrote fw/sc6_bmom.h up to degree', mx)
