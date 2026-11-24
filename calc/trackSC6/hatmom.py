"""SC6 hat moments by Fischer (Laplacian) duality -- own derivation, nothing read from other tracks' code.

Setting (Euclidean).  The external momentum of every Forcer integral is pbar (purely 4-dimensional, pbar^2 = 1).
Write k_i = (k_i.pbar) pbar + x_i (i = 1, 2); x_i live in the n = d-1 dimensional complement of pbar, and the
m = d-4 dimensional hat space lies inside that complement.  The integrand depends on x_1, x_2 only through their
Gram matrix G_ij = x_i.x_j, apart from the explicitly separated hat quantities
     H_ij = xhat_i.xhat_j ,   U_i = xhat_i.phat ,   eta = phat^2   (phat a fixed vector in the hat space).
Needed: the O(n) average  T(a,b,c,e,f) = E[H11^a H12^b H22^c U1^e U2^f] / eta^((e+f)/2)  as a polynomial in G.

Step 1 (phat direction): by the O(m) invariance of the hat space,
     E[(u.phat)(v.phat)...] = eta^s (sum over perfect matchings of the 2s vectors of products of hat dot products)
                              / (m (m+2) ... (m+2s-2)).
Step 2 (Fischer duality): the Haar average P is the orthogonal projection onto O(n) invariants for the Fischer
inner product <f,g> = g(d/dx) f |_{x=0}, which is O(n) invariant.  With G^beta = G11^b1 G12^b2 G22^b3 one has
G^beta(d/dx) = D11^b1 D12^b2 D22^b3 (Dij = d/dx_i . d/dx_j), so
     sum_gamma c_gamma <G^gamma, G^beta> = <f, G^beta> = D^beta f ,
i.e. a linear system M c = r with M_{beta gamma} = D^beta G^gamma (operators in N = n dimensions) and
r_beta = D^beta Q(H) (the same operators act on a function of the hat coordinates only as m-dimensional ones).
On polynomials in a Gram matrix (a, b, c) = (G11, G12, G22) in N dimensions:
     D11 f = 2N f_a + 4a f_aa + 4b f_ab + c f_bb
     D22 f = 2N f_c + 4c f_cc + 4b f_bc + a f_bb
     D12 f = N f_b + 2a f_ab + 2c f_bc + 4b f_ac + b f_bb
Usage:  python3 -I hatmom.py DEG     -> hatmom.pkl, hatmom.h (FORM table HT, coefficients expanded to ep^6)
        python3 -I hatmom.py mc      -> Monte-Carlo check at integer (n, m) = (6, 3)
"""
import sys, pickle, math
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

m = sp.Symbol('m')
PM = QQ[m]                       # polynomials in m
K = QQ.frac_field(m)
R, a, b, c = ring('a,b,c', PM)
mP = PM.convert(m)
EPORD = 6


def D(f, which, N):
    fa, fb, fc = f.diff(a), f.diff(b), f.diff(c)
    if which == 11:
        return 2 * N * fa + 4 * a * fa.diff(a) + 4 * b * fa.diff(b) + c * fb.diff(b)
    if which == 22:
        return 2 * N * fc + 4 * c * fc.diff(c) + 4 * b * fb.diff(c) + a * fb.diff(b)
    return N * fb + 2 * a * fa.diff(b) + 2 * c * fb.diff(c) + 4 * b * fa.diff(c) + b * fb.diff(b)


def Dbeta(f, beta, N):
    for which, k in zip((11, 12, 22), beta):
        for _ in range(k):
            f = D(f, which, N)
    return f


def const(f):
    if f == 0:
        return PM.zero
    assert f.is_ground, f
    return f.coeff(1)


def monos_bideg(d1, d2):
    out = []
    for j in range(0, min(d1, d2) + 1):
        if (d1 - j) % 2 == 0 and (d2 - j) % 2 == 0:
            out.append(((d1 - j) // 2, j, (d2 - j) // 2))
    return out


_Minv = {}


def fischer_inverse(d1, d2, Nfull=None):
    key = (d1, d2, Nfull)
    if key not in _Minv:
        B = monos_bideg(d1, d2)
        N = mP + 3 if Nfull is None else Nfull
        rows = [[K.convert(const(Dbeta(a ** g[0] * b ** g[1] * c ** g[2], beta, N))) for g in B] for beta in B]
        _Minv[key] = (B, DomainMatrix(rows, (len(B), len(B)), K).inv())
    return _Minv[key]


def average(Q, Nfull=None):
    """Q in R (polynomial in the hat Gram) -> {(i,j,k): coefficient in K} of E[Q | G].
    Nfull: dimension of the full complement (default m+3); Nfull = m is the identity test."""
    pieces = {}
    for (i, j, k), cf in Q.terms():
        bd = (2 * i + j, j + 2 * k)
        pieces[bd] = pieces.get(bd, R.zero) + cf * a ** i * b ** j * c ** k
    out = {}
    for (d1, d2), P in pieces.items():
        if (d1, d2) == (0, 0):
            out[(0, 0, 0)] = out.get((0, 0, 0), K.zero) + K.convert(P.coeff(1))
            continue
        B, Minv = fischer_inverse(d1, d2, Nfull)
        rhs = DomainMatrix([[K.convert(const(Dbeta(P, beta, mP)))] for beta in B], (len(B), 1), K)
        sol = Minv * rhs
        for idx, g in enumerate(B):
            v = sol[idx, 0].element
            if v != 0:
                out[g] = out.get(g, K.zero) + v
    return out


def matchings(lst):
    if not lst:
        yield []
        return
    x = lst[0]
    for i in range(1, len(lst)):
        for mm in matchings(lst[1:i] + lst[i + 1:]):
            yield [(x, lst[i])] + mm


def u_average(e, f):
    """(polynomial in hat Gram, scalar denominator) with E_phat[U1^e U2^f]/eta^s = poly/den"""
    s = (e + f) // 2
    vecs = [1] * e + [2] * f
    gram = {(1, 1): a, (1, 2): b, (2, 1): b, (2, 2): c}
    tot = R.zero
    for mm in matchings(list(range(len(vecs)))):
        t = R.one
        for (x, y) in mm:
            t *= gram[(vecs[x], vecs[y])]
        tot += t
    den = K.one
    for j in range(s):
        den *= K.convert(mP + 2 * j)
    return tot, den


def table_entry(i, j, k, e, f):
    if (e + f) % 2:
        return {}
    num, den = u_average(e, f)
    av = average(a ** i * b ** j * c ** k * num)
    return {g: v / den for g, v in av.items()}


def entries(deg):
    out = []
    for tot in range(0, deg + 1):
        for ef in range(0, 5):
            r = tot - ef // 2
            if r < 0:
                continue
            for i in range(r + 1):
                for j in range(r + 1 - i):
                    for e in range(ef + 1):
                        out.append((i, j, r - i - j, e, ef - e))
    return out


def ep_series(cf):
    """element of QQ(m) -> rational coefficients of ep^0..ep^EPORD at m = -2 ep"""
    ep = sp.Symbol('ep')
    nu = sp.Poly(sp.expand(PM.to_sympy(K.numer(cf)).subs(m, -2 * ep)), ep)
    de = sp.Poly(sp.expand(PM.to_sympy(K.denom(cf)).subs(m, -2 * ep)), ep)
    nl = [nu.coeff_monomial(ep ** k) for k in range(EPORD + 1)]
    dl = [de.coeff_monomial(ep ** k) for k in range(EPORD + 1)]
    assert dl[0] != 0
    out = []
    for k in range(EPORD + 1):
        s = nl[k] - sum(dl[j] * out[k - j] for j in range(1, k + 1))
        out.append(sp.Rational(s) / dl[0])
    return out


def form_table(tab):
    lines = ['* generated by calc/trackSC6/hatmom.py (Fischer duality), m = -2ep, n = 3-2ep;',
             '* HT(i,j,k,e,f) = E[H11^i H12^j H22^k U1^e U2^f] (eta^((e+f)/2) included), ep-expanded to ep^%d' % EPORD,
             'CTable,sparse,HT(5);']
    for key in sorted(tab):
        terms = []
        for g, cf in sorted(tab[key].items()):
            co = ep_series(cf)
            s = '+'.join('(%s)*ep^%d' % (x, k) for k, x in enumerate(co) if x != 0)
            if s:
                terms.append('(%s)*G11^%d*G12^%d*G22^%d' % (s, g[0], g[1], g[2]))
        rhs = '+'.join(terms) if terms else '0'
        s = (key[3] + key[4]) // 2
        if s and terms:
            rhs = 'eta^%d*(%s)' % (s, rhs)
        lines.append('Fill HT(%d,%d,%d,%d,%d) = %s;' % (key + (rhs,)))
    return '\n'.join(lines) + '\n'


def tosym(d):
    G11, G12, G22 = sp.symbols('G11 G12 G22')
    return sum(K.to_sympy(v) * G11 ** g[0] * G12 ** g[1] * G22 ** g[2] for g, v in d.items())


def mc_check(nsamp=200000, seed=1):
    """Monte Carlo at (n, m) = (6, 3): random fixed x1, x2 in R^6, Haar rotations; hat = first 3 coordinates,
    phat = unit vector e1 (eta = 1).  Compare averages with the table at m = 3."""
    import numpy as np
    rng = np.random.default_rng(seed)
    nD, mD = 6, 3
    x1 = rng.normal(size=nD); x2 = rng.normal(size=nD)
    G = {'G11': x1 @ x1, 'G12': x1 @ x2, 'G22': x2 @ x2}
    keys = [(1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (1, 0, 1, 0, 0), (0, 2, 0, 0, 0), (2, 1, 0, 0, 0), (1, 1, 1, 0, 0),
            (0, 0, 0, 2, 0), (0, 0, 0, 1, 1), (1, 0, 0, 1, 1), (0, 1, 0, 2, 0), (0, 0, 0, 2, 2), (0, 0, 0, 3, 1),
            (1, 1, 0, 2, 0), (0, 2, 1, 0, 2), (2, 0, 1, 1, 1), (1, 2, 1, 0, 0), (0, 0, 0, 4, 0), (2, 1, 1, 0, 0),
            (1, 2, 1, 2, 0), (3, 1, 0, 0, 0)]
    acc = {k: 0.0 for k in keys}
    acc2 = {k: 0.0 for k in keys}
    nb, batch = 0, 20000
    while nb < nsamp:
        Z = rng.normal(size=(batch, nD, nD))
        Qm, Rm = np.linalg.qr(Z)
        Qm = Qm * np.sign(np.diagonal(Rm, axis1=1, axis2=2))[:, None, :]
        y1 = Qm @ x1; y2 = Qm @ x2
        h1 = y1[:, :mD]; h2 = y2[:, :mD]
        H11 = (h1 * h1).sum(1); H12 = (h1 * h2).sum(1); H22 = (h2 * h2).sum(1)
        U1 = h1[:, 0]; U2 = h2[:, 0]
        for k in keys:
            v = H11 ** k[0] * H12 ** k[1] * H22 ** k[2] * U1 ** k[3] * U2 ** k[4]
            acc[k] += v.sum(); acc2[k] += (v * v).sum()
        nb += batch
    lines = ['Monte Carlo check of the Fischer-duality table at (n, m) = (6, 3), %d Haar rotations of fixed x1, x2' % nsamp]
    worst = 0.0
    for k in keys:
        mean = acc[k] / nb
        err = math.sqrt(max(acc2[k] / nb - mean ** 2, 0) / nb)
        exact = float(tosym(table_entry(*k)).subs(m, 3).subs({sp.Symbol(s): v for s, v in G.items()}))
        pull = (mean - exact) / err if err > 0 else 0.0
        worst = max(worst, abs(pull))
        lines.append('  %-18s exact % .6f   MC % .6f +- %.6f   pull % .2f' % (k, exact, mean, err, pull))
    lines.append('max |pull| = %.2f  ->  %s' % (worst, 'PASS' if worst < 4.5 else 'FAIL'))
    return '\n'.join(lines)


if __name__ == '__main__':
    if sys.argv[1] == 'mc':
        print(mc_check())
        sys.exit()
    deg = int(sys.argv[1])
    tab = {key: table_entry(*key) for key in entries(deg)}
    pickle.dump({k: tosym(v) for k, v in tab.items()}, open('hatmom.pkl', 'wb'))
    open('hatmom.h', 'w').write(form_table(tab))
    n = m + 3
    G11, G12, G22 = sp.symbols('G11 G12 G22')
    print('hat-moment table to degree', deg, ':', len(tab), 'entries')
    chk = [('E[H11] = m/n G11', (1, 0, 0, 0, 0), m / n * G11),
           ('E[H12] = m/n G12', (0, 1, 0, 0, 0), m / n * G12),
           ('E[H11^2] = m(m+2)/(n(n+2)) G11^2', (2, 0, 0, 0, 0), m * (m + 2) / (n * (n + 2)) * G11 ** 2),
           ('E[H11^3] = m(m+2)(m+4)/(n(n+2)(n+4)) G11^3', (3, 0, 0, 0, 0), m * (m + 2) * (m + 4) / (n * (n + 2) * (n + 4)) * G11 ** 3),
           ('E[U1^2]/eta = G11/n', (0, 0, 0, 2, 0), G11 / n), ('E[U1 U2]/eta = G12/n', (0, 0, 0, 1, 1), G12 / n),
           ('E[U1^4]/eta^2 = 3 G11^2/(n(n+2))', (0, 0, 0, 4, 0), 3 * G11 ** 2 / (n * (n + 2)))]
    for t, key, ex in chk:
        if key in tab:
            print('  [%s] %s' % ('PASS' if sp.simplify(tosym(tab[key]) - ex) == 0 else 'FAIL', t))
    # identity test: if the hat space were the whole complement (N = m in the Gram system) the average of any
    # polynomial in the hat Gram is the polynomial itself
    bad = 0
    for key in [(1, 0, 1, 0, 0), (0, 2, 0, 0, 0), (2, 1, 1, 0, 0), (1, 2, 2, 0, 0), (0, 4, 0, 0, 0), (3, 0, 2, 0, 0)]:
        if sum(key[:3]) > deg:
            continue
        av = average(a ** key[0] * b ** key[1] * c ** key[2], Nfull=mP)
        if av != {key[:3]: K.one}:
            bad += 1
    print('  [%s] identity test (hat space = whole complement reproduces the monomial)' % ('PASS' if bad == 0 else 'FAIL'))
