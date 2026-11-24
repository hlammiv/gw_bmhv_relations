"""Track L2, one loop: BMHV - NDR for the vertex functions at general xi.

Method.  Each diagram is Taylor-expanded in the external momenta to the order of its superficial degree omega and only
the terms of exactly that order are kept; every propagator carries the same auxiliary mass m in the denominator only
(IR rearrangement).  All integrals are then logarithmically divergent one-loop tadpoles,
   Int d^dk/(i pi^{d/2}) e^{eps gamma} (k^2)^r/(k^2-m^2)^{r+2} = [prod_{j=2}^{r+1}(j-eps)/(r+1)!] / eps   (m = 1),
whose pole equals the UV pole of the massless function.  The BMHV - NDR difference of such a coefficient is a rational
number (eps x 1/eps from the numerator algebra) and does not depend on the IR regulator.
Scheme B: Dirac algebra, external indices and every loop-momentum component contracted with them four-dimensional;
   (kbar^2)^a (khat^2)^b -> (k^2)^{a+b} (2)_a (-eps)_b / (2-eps)_{a+b};  khat appears only through d-dim k^2.
Scheme N: everything d-dimensional (anticommuting gamma5; chiral closed loop = 1/2 vector loop, gamma5-odd parts not
   kept; they multiply d_R^{abc} and D_R^{abcd} and cancel for an anomaly-free representation).
Normalisation: each function is given as X in units of a = g^2/16pi^2 times the corresponding tree vertex i Gamma_tree
(Feynman rules of 2004.14398: vertex i g T gammabar P_R, fermion i kslash/k^2, gluon -i[g-(1-xi)kk/k^2]/k^2,
three-gluon g f[...], ghost i/k^2, ghost vertex -g f^{abc} p_out, R-bar c psi vertex -g T P_R).  The NDR poles are
checked against the singular counterterms of 2004.14398, Eq. (SingularCT1Loop_NoScalarContrib) (pole = - counterterm).
Run: python3 oneloop.py"""
from itertools import product, permutations
import sympy as sp
from flint import fmpq_mpoly_ctx, Ordering, fmpq
from algebra import Alg, idx, vec, vadd, vneg, isidx

ctx1 = fmpq_mpoly_ctx.get(['kb2', 'kh2', 'xi', 'eps'], Ordering.lex)
kb2, kh2, xi, eps = ctx1.gens()
ONE = ctx1.from_dict({}) + 1
EXT = ('P1', 'P2')
sE, sXi = sp.symbols('eps xi')


def sp1(t, a, b):
    if a == 'K' and b == 'K':
        return kb2 if t == 4 else kb2 + kh2
    return None


A = Alg(ctx1, sp1, 4 - 2 * eps)
K = vec(K=1)
P1, P2 = vec(P1=1), vec(P2=1)


def deg(key):
    return sum((1 for p in key for x in p[1:] if x in EXT))


def trunc(e, N):
    return {k: v for k, v in e.items() if deg(k) <= N}


def mulN(a, b, N):
    return trunc(A.mul(trunc(a, N), trunc(b, N)), N)


def taylor(numer, shifts, N):
    """numer: expression; shifts: list of external vectors q_j (one per propagator 1/((k+q_j)^2 - m^2)).
       returns dict {extra power n_tot: expression of degree exactly N}"""
    out = {}
    series = []
    for q in shifts:
        if len(q) == 0:
            series.append([(0, A.scalar(1))])
            continue
        X = A.add(A.smul(A.pair('D', K, q), 2), A.pair('D', q, q))
        terms = [(0, A.scalar(1))]
        cur = A.scalar(1)
        for n in range(1, N + 1):
            cur = mulN(cur, X, N)
            terms.append((n, A.smul(cur, (-1) ** n)))
        series.append(terms)
    numer = trunc(numer, N)
    for choice in product(*series):
        ntot = sum(c[0] for c in choice)
        e = numer
        for c in choice:
            e = mulN(e, c[1], N)
        e = {k: v for k, v in e.items() if deg(k) == N}
        if e:
            out[ntot] = A.add(out.get(ntot, {}), e)
    return out


def matchings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for j in range(1, len(lst)):
        rest = lst[1:j] + lst[j + 1:]
        for m in matchings(rest):
            yield [(a, lst[j])] + m


def tensor_reduce(e, sc):
    """replace products of 2j (K, x) pairs by symmetrised metrics; returns dict {key: (poly, j)}"""
    out = {}
    for key, c in e.items():
        kp = [p for p in key if 'K' in p[1:]]
        rest = [p for p in key if 'K' not in p[1:]]
        if len(kp) % 2:
            continue
        xs = [p[2] if p[1] == 'K' else p[1] for p in kp]
        j = len(xs) // 2
        t = 4 if sc == 'B' else 'D'
        acc = {}
        for m in matchings(xs):
            term = {tuple(sorted(rest, key=repr)): ONE}
            for x, y in m:
                x = x if isidx(x) else vec(**{x: 1})
                y = y if isidx(y) else vec(**{y: 1})
                term = A._mul_raw(term, A.pair(t, x, y))
            acc = A.add(acc, term)
        acc = A.contract(acc)
        KK = kb2 if sc == 'B' else kb2 + kh2
        fac = c * KK ** j if j else c
        for k2, v in acc.items():
            k2n = tuple(sorted(((None,) + p[1:] for p in k2), key=repr))     # drop metric type
            out.setdefault((k2n, j), ONE * 0)
            out[(k2n, j)] = out[(k2n, j)] + v * fac
    return out


def poch(x, n):
    r = sp.Integer(1)
    for i in range(n):
        r *= (x + i)
    return r


def integrate(poly, ntot, j, sc):
    """sum over monomials kb2^a kh2^b xi^c eps^e; denominator power ntot; tensor-reduction denominator of rank 2j"""
    n = 4 if sc == 'B' else 4 - 2 * sE
    tred = sp.Integer(1)
    for i in range(j):
        tred *= (n + 2 * i)
    tot = 0
    for mon, c in poly.terms():
        a, b, cx, ce = mon
        r = a + b
        assert ntot == r + 2, ('not log divergent', ntot, r)
        mom = poch(2, a) * poch(-sE, b) / poch(2 - sE, r)
        tad = poch(2 - sE, r) / sp.factorial(r + 1) / sE
        tot += sp.Rational(int(c.p), int(c.q)) * sXi ** cx * sE ** ce * mom * tad
    return tot / tred


def evaluate(terms, sc, N, post=1):
    """post: sympy factor (function of eps) applied before the Laurent expansion.  terms: list of (numerator expression, list of shifts, base denominator power); returns {structure: sympy}"""
    res = {}
    for numer, shifts, extra in terms:
        tay = taylor(numer, shifts, N)
        for nt, e in tay.items():
            ntot = len(shifts) + nt + extra
            for (k, j), poly in tensor_reduce(e, sc).items():
                v = integrate(poly, ntot, j, sc)
                res[k] = res.get(k, 0) + v
    return {k: sp.expand(sp.series(sp.together(v * post), sE, 0, 1).removeO()) for k, v in res.items()
            if sp.simplify(v) != 0}


def glprop(i, j, q):
    """gluon propagator numerator options: (expr, extra power, factor) ; massive denominators"""
    return [(A.pair('D', i, j), 0, ONE), (A.smul(A.mul(A.pair('D', i, q), A.pair('D', j, q)), -1), 1, ONE - xi)]


def with_gluons(base, glines, shifts, extra=0):
    """expand gluon propagators; glines: list of (i, j, momentum vector, shift-or-None); returns term list"""
    out = []
    for ch in product(*[glprop(i, j, q) for (i, j, q, _) in glines]):
        ex = list(base) + [c[0] for c in ch]
        fac = ONE
        sh = list(shifts)
        ext = extra
        for c, g in zip(ch, glines):
            fac = fac * c[2]
            if c[1]:
                sh.append(g[3])          # longitudinal: one more power of that propagator
        out.append((A.smul(A.mul(*ex), fac), sh, ext))
    return out


# ------------------------------------------------------------------------------------------------ functions
mu, nu, rho, sg = idx(1), idx(2), idx(3), idx(4)
r1, r2, b1, b2, c1, c2 = (idx(n) for n in (11, 12, 13, 14, 15, 16))


def ty(sc):
    return 4 if sc == 'B' else 'D'


def nd(sc):
    return 4 if sc == 'B' else 4 - 2 * sE


def fermion_se(sc):
    """s: Sigma coefficient of pslash P_R, = -C_2 Int tr[p g^r (k+p) g^s] P_rs /(4 p^2) ; units a C_2"""
    t = ty(sc)
    base = [A.trace([P1, r1, vadd(K, P1), r2], t)]
    terms = with_gluons(base, [(r1, r2, K, vec())], [vec(), P1])
    res = evaluate([(A.smul(e, fmpq(-1, 4)), s, x) for e, s, x in terms], sc, 2)
    return res      # structure ((P1,P1)) ; value = s * p^2


def vertex_abelian(sc):
    """(C_2 - C_A/2) Int c[g^r k g^mu k g^s P_rs] / D^3 ; c = Tr[g_mu S^mu]/(4 n)"""
    t = ty(sc)
    base = [A.trace([mu, r1, K, mu, K, r2], t)]
    terms = with_gluons(base, [(r1, r2, K, vec())], [vec(), vec(), vec()])
    return evaluate(terms, sc, 0, post=1 / (sp.Integer(4) * nd(sc)))


def vertex_nonabelian(sc):
    """(C_A/2) Int c[g^s (-k) g^r P_{r b}(k) P_{s c}(k) V^{mu b c}(0, k, -k)] / D^3"""
    t = ty(sc)
    V = A.v3('D', (mu, vec()), (b1, K), (c1, vneg(K)))
    base = [A.trace([mu, r2, vneg(K), r1], t), V]           # Tr[g_mu g^s (-k) g^r]  (projection gamma_mu in front)
    terms = with_gluons(base, [(r1, b1, K, vec()), (r2, c1, K, vec())], [vec(), vec(), vec()])
    return evaluate(terms, sc, 0, post=1 / (sp.Integer(4) * nd(sc)))


def rbar_c_psi(sc):
    """(C_A/2) Int c[kslash g^nu P_{nu la} k^la] / D^3,  c = Tr[S]/4"""
    t = ty(sc)
    base = [A.trace([K, r1], t), A.pair('D', r2, K)]
    terms = with_gluons(base, [(r1, r2, K, vec())], [vec(), vec(), vec()])
    return evaluate([(A.smul(e, fmpq(1, 4)), s, x) for e, s, x in terms], sc, 0)


def gluon_se(sc):
    """X^{mu nu} = -Int (1/2) Tr[g^mu k g^nu (k+p)] / (D D'),  order p^2"""
    t = ty(sc)
    e = A.smul(A.trace([mu, K, nu, vadd(K, P1)], t), fmpq(-1, 2))
    return evaluate([(e, [vec(), P1], 0)], sc, 2)


def three_gluon(sc):
    """X = -I^{mu nu rho}, I = Int (1/2) Tr[g^mu k g^nu (k-p2) g^rho (k-p2-p3)] / D^3, p3 = -p1-p2; order p^1"""
    t = ty(sc)
    p3 = vneg(vadd(P1, P2))
    q2 = vneg(P2)
    q3 = vadd(vneg(P2), vneg(p3))          # = p1
    e = A.smul(A.trace([mu, K, nu, vadd(K, q2), rho, vadd(K, q3)], t), fmpq(-1, 2))
    return evaluate([(e, [vec(), q2, q3], 0)], sc, 1)


def four_gluon(sc):
    """X = sum over orderings (0,s1,s2,s3) of tr(T^0 T^s1 T^s2 T^s3) Int (1/2) Tr[g^0 k g^s1 k g^s2 k g^s3 k]/D^4;
       units: i Gamma = -i g^2 a X.  returns {(colour ordering, lorentz structure): value}"""
    t = ty(sc)
    legs = [idx(1), idx(2), idx(3), idx(4)]
    out = {}
    for perm in permutations([1, 2, 3]):
        order = (0,) + perm
        e = A.smul(A.trace([legs[order[0]], K, legs[order[1]], K, legs[order[2]], K, legs[order[3]], K], t), fmpq(1, 2))
        r = evaluate([(e, [vec()] * 4, 0)], sc, 0)
        for k, v in r.items():
            out[(order, k)] = out.get((order, k), 0) + v
    return out


# ------------------------------------------------------------------------------------------------ helpers
def split(v):
    v = sp.expand(v)
    pole = sp.expand(v.coeff(sE, -1))
    fin = sp.expand(v - pole / sE)
    return pole, fin


def show(name, rN, rB):
    keys = sorted(set(rN) | set(rB), key=repr)
    print('---', name)
    diff = {}
    for k in keys:
        n, b = rN.get(k, 0), rB.get(k, 0)
        pn, fn = split(n)
        pb, fb = split(b)
        diff[k] = sp.factor(fb - fn)
        print('   %-60s NDR pole %-14s BMHV pole %-14s  B-N finite %s' % (str(k), sp.factor(pn), sp.factor(pb), diff[k]))
    return diff


def canon_trace(t):
    t = tuple(t)
    j = t.index(0)
    return t[j:] + t[:j]


def lor(i, j, k, l):
    """canonical key of g_{ij} g_{kl} for legs 0..3 (indices idx(1..4))"""
    pr = lambda a, b: (None,) + tuple(sorted((idx(a + 1), idx(b + 1)), key=repr))
    return tuple(sorted((pr(i, j), pr(k, l)), key=repr))


def four_gluon_check(rN, rB):
    """returns (loop B-N, finite counterterm of 2004.14398, expected (5/6) S_2 x tree) in units -i g^2 a,
       as dicts {(trace ordering, lorentz key): coefficient}"""
    diff = {}
    poleN = {}
    for k in set(rN) | set(rB):
        pn, fn = split(rN.get(k, 0))
        pb, fb = split(rB.get(k, 0))
        diff[(canon_trace(k[0]), k[1])] = diff.get((canon_trace(k[0]), k[1]), 0) + fb - fn
        poleN[(canon_trace(k[0]), k[1])] = poleN.get((canon_trace(k[0]), k[1]), 0) + pn
    fct = {}
    for p in permutations(range(4)):
        key = (canon_trace(p), lor(p[0], p[1], p[2], p[3]))
        fct[key] = fct.get(key, 0) - sp.Rational(1, 12)
    # tree / S_2 in units -i g^2 :  f^{xye} f^{zwe} S_2 = -tr([x,y][z,w])
    def ff(x, y, z, w):
        out = {}
        for t, c in (((x, y, z, w), 1), ((x, y, w, z), -1), ((y, x, z, w), -1), ((y, x, w, z), 1)):
            out[canon_trace(t)] = out.get(canon_trace(t), 0) - c
        return out
    tree = {}
    for colour, lz in ((ff(0, 1, 2, 3), [(lor(0, 2, 1, 3), 1), (lor(0, 3, 1, 2), -1)]),
                       (ff(0, 2, 1, 3), [(lor(0, 1, 2, 3), 1), (lor(0, 3, 1, 2), -1)]),
                       (ff(0, 3, 1, 2), [(lor(0, 1, 2, 3), 1), (lor(0, 2, 1, 3), -1)])):
        for t, c in colour.items():
            for l, cl_ in lz:
                tree[(t, l)] = tree.get((t, l), 0) + c * cl_
    return diff, fct, tree, poleN

def main():
    R = sp.Rational
    out = {}
    for sc in ('N', 'B'):
        out[sc] = dict(se=fermion_se(sc), va=vertex_abelian(sc), vn=vertex_nonabelian(sc), rc=rbar_c_psi(sc),
                       gg=gluon_se(sc), g3=three_gluon(sc), g4=four_gluon(sc))
    return out


if __name__ == '__main__':
    o = main()
    for k in ('se', 'va', 'vn', 'rc', 'gg', 'g3'):
        show(k, o['N'][k], o['B'][k])
    C2, CA, S2 = sp.symbols('C_2 C_A S_2')
    R = sp.Rational
    g = lambda k, key=(): split(o[k].get(key, 0))
    d = lambda k, key=(): sp.simplify(split(o['B'][k].get(key, 0))[1] - split(o['N'][k].get(key, 0))[1])
    pp = ((None, 'P1', 'P1'),)
    print('=== summary: Delta = (BMHV + finite counterterm of 2004.14398) - NDR, units a x tree; prediction from')
    print('    z_psi = (7+5xi)/6 C_2, z_G = 5/6 S_2, z_g = -z_G/2, z_c = z_G (ghosts scale like G), z_xi = z_G')
    dse = d('se', pp)
    print('psibar psi :  NDR pole', sp.factor(C2 * split(o['N']['se'][pp])[0]), '(BM: xi C_2) ; Delta =', sp.factor(C2 * (dse + R(5, 6) + sXi / 6)), '; predicted z_psi')
    pv = sp.factor((C2 - CA / 2) * split(o['N']['va'][()])[0] + CA / 2 * split(o['N']['vn'][()])[0])
    dv = sp.factor(sp.expand((C2 - CA / 2) * d('va') + CA / 2 * d('vn')))
    print('psibar G psi: NDR pole', pv, '(BM: xi C_2 + (3+xi)/4 C_A) ; Delta =', dv, '(no finite vertex counterterm) ; predicted z_psi + z_g + z_G/2 = z_psi')
    print('Rbar c psi :  NDR pole', sp.factor(CA / 2 * split(o['N']['rc'][()])[0]), '(BM: xi C_A/2) ; Delta =', sp.factor(CA / 2 * d('rc') - sXi * CA / 4), '; predicted z_g + z_c/2 = 0')
    kA = ((None, 'P1', 'P1'), (None, idx(1), idx(2)))
    kB = ((None, 'P1', idx(1)), (None, 'P1', idx(2)))
    dA, dB = d('gg', kA), d('gg', kB)
    # finite counterterm (S_2/6)(5 S_GG - int G d^2 G): T += 5/6 - 1/3, N += 1/3
    print('G G        :  BMHV-NDR T =', -dA, ' N =', dA + dB, ';  with counterterm T =', -dA + R(5, 6) - R(1, 3), ' N =', dA + dB + R(1, 3), ' (units S_2); predicted z_G = 5/6, N = 0')
    k3 = ((None, 'P1', idx(3)), (None, idx(1), idx(2)))
    print('G G G      :  BMHV-NDR =', d('g3', k3), 'x tree (all six structures, general momenta) ; with counterterm (1/6) S_GGG:', d('g3', k3) + R(1, 6), '; predicted z_g + 3/2 z_G = 5/6')
    print('ghost sector (cbar c, cbar G c, rho c, rho G c, zeta c c): no fermion at one loop, Delta = 0 identically; predicted (z_c - z_G)/2 = 0, z_g + z_c/2 = 0')
    diff, fct, tree, poleN = four_gluon_check(o['N']['g4'], o['B']['g4'])
    keys = sorted(set(diff) | set(fct) | set(tree), key=repr)
    print('--- four-gluon (units -i g^2 a; trace ordering, Lorentz pairing): NDR pole | loop B-N | fct | (B-N)+fct | (5/6) tree | (2/3) tree')
    ok_pole = ok = True
    for k in keys:
        d, f, t, pn = (sp.nsimplify(x.get(k, 0)) for x in (diff, fct, tree, poleN))
        print('  ', k[0], [x[1:] for x in k[1]], pn, d, f, sp.simplify(d + f), sp.Rational(5, 6) * t, sp.Rational(2, 3) * t)
        ok_pole &= sp.simplify(pn - sp.Rational(2, 3) * t) == 0
        ok &= sp.simplify(d + f - sp.Rational(5, 6) * t) == 0
    print('four-gluon: NDR pole = (2/3) S_2 x tree:', ok_pole, ';   (B-N) + finite counterterm = (5/6) S_2 x tree:', ok)
