"""Referee (Track L2 vertices): one-loop BMHV - NDR rational terms by EXPLICIT Clifford matrices in integer
dimension D = 4..11, then analytic continuation in D.  Written without reading calc/trackL2.

Method.  Every diagram is Taylor-expanded in external momenta to its superficial degree (zero external momenta for the
log-divergent vertices), all denominators carry the same mass, numerators massless.  Each term is then
  coef(D) * Int (k^2)^j / (k^2+m^2)^(j+2),
whose 1/eps residue is the same (=1) for every j.  Tensor numerators are averaged exactly with
<k^a1 ... k^a2n> = (k^2)^n/(D(D+2)...(D+2n-2)) * sum over pairings of deltas, and the remaining gamma strings are
evaluated with explicit Euclidean gamma matrices of the D-dimensional Clifford algebra (odd D allowed: every
contracted index value occurs an even number of times, so no epsilon tensor can arise).
BMHV: gamma5 = g0 g1 g2 g3, vertices gbar^mu P_R (index restricted to 0..3), propagators full D-dim kslash.
NDR: chiral = vector theory (no gamma5) times P_R; fermion loops x 1/2.
coef_B(D) - coef_N(D) vanishes at D=4 (identical algebra); the rational term is  -2 d/dD (coef_B - coef_N) at D=4,
the NDR pole is coef_N(4).  We print ratios rational/pole, which are free of all normalisation and sign conventions.
"""
import itertools
import numpy as np
import sympy as sp
from fractions import Fraction

XI = sp.Symbol('xi')
DD = sp.Symbol('d')


# ---------------------------------------------------------------- Clifford algebra
def gammas(D):
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    n = D // 2
    G = []
    for j in range(n):
        for s in (s1, s2):
            m = np.array([[1]], dtype=complex)
            for i in range(n):
                m = np.kron(m, s3 if i < j else (s if i == j else I2))
            G.append(m)
    if D % 2 == 1:
        m = np.array([[1]], dtype=complex)
        for i in range(n):
            m = np.kron(m, s3)
        G.append(m)
    G = np.array(G)
    N = G.shape[1]
    for a in range(D):
        for b in range(D):
            ac = G[a] @ G[b] + G[b] @ G[a]
            assert np.allclose(ac, 2 * (a == b) * np.eye(N))
    return G


class Alg:
    def __init__(self, D):
        self.D = D
        self.G = gammas(D)
        self.N = self.G.shape[1]
        self.GB = self.G.copy()
        self.GB[4:] = 0
        g5 = self.G[0] @ self.G[1] @ self.G[2] @ self.G[3]
        assert np.allclose(g5 @ g5, np.eye(self.N))
        for a in range(D):
            if a < 4:
                assert np.allclose(g5 @ self.G[a], -self.G[a] @ g5)
            else:
                assert np.allclose(g5 @ self.G[a], self.G[a] @ g5)
        self.M = {'PR': (np.eye(self.N) + g5) / 2, 'PL': (np.eye(self.N) - g5) / 2, '1': np.eye(self.N)}


# ---------------------------------------------------------------- terms
# A term: (coef [sympy], slots [list], kvec [list of labels: scalar factors k_label], deltas [list of label pairs])
# slot kinds: ('G', lab) full gamma, ('B', lab) barred gamma, ('K',) kslash, ('M', name) fixed matrix
def mul(*factors):
    """each factor is a list of alternative terms; returns the expanded list of terms"""
    out = []
    for combo in itertools.product(*factors):
        c = sp.Integer(1)
        sl, kv, de = [], [], []
        for (cc, s, k, d) in combo:
            c *= cc
            sl += s
            kv += k
            de += d
        out.append((c, sl, kv, de))
    return out


def slots(*s):
    return [(sp.Integer(1), list(s), [], [])]


def gprop(a, b):
    """gluon propagator numerator delta_ab - (1-xi) k_a k_b / k^2"""
    return [(sp.Integer(1), [], [], [(a, b)]), (-(1 - XI), [], [a, b], [])]


def kfac(*labs, c=1):
    return [(sp.Integer(c), [], list(labs), [])]


def pairings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for i in range(1, len(lst)):
        rest = lst[1:i] + lst[i + 1:]
        for p in pairings(rest):
            yield [(a, lst[i])] + p


LETTERS = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def evaluate(alg, term, ext, trace=False):
    """returns sympy coefficient * matrix (or trace) after exact angular average; ext: label -> fixed value"""
    coef, sl, kv, de = term
    kpos = [('s', i) for i, s in enumerate(sl) if s[0] == 'K'] + [('v', j) for j in range(len(kv))]
    n2 = len(kpos)
    if n2 % 2:
        return None
    n = n2 // 2
    denom = 1
    for i in range(n):
        denom *= (alg.D + 2 * i)
    total = 0
    cnt = itertools.count()
    for P in pairings(kpos):
        s2 = list(sl)
        dl = list(de)
        for (x, y) in P:
            if x[0] == 's' and y[0] == 's':
                lab = 'kk%d' % next(cnt)
                s2[x[1]] = ('G', lab)
                s2[y[1]] = ('G', lab)
            elif x[0] == 's':
                s2[x[1]] = ('G', kv[y[1]])
            elif y[0] == 's':
                s2[y[1]] = ('G', kv[x[1]])
            else:
                dl.append((kv[x[1]], kv[y[1]]))
        total = total + contract(alg, s2, dl, ext, trace)
    return coef, total / denom


def contract(alg, sl, dl, ext, trace):
    # union-find over labels
    par = {}

    def f(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for s in sl:
        if s[0] in 'GB':
            f(s[1])
    for a, b in dl:
        par[f(a)] = f(b)
    classes = {}
    for x in list(par):
        classes.setdefault(f(x), set()).add(x)
    scal = 1
    fixed = {}
    for r, cl in classes.items():
        ev = {ext[x] for x in cl if x in ext}
        nslots = sum(1 for s in sl if s[0] in 'GB' and f(s[1]) == r)
        if len(ev) > 1:
            return 0
        if ev:
            fixed[r] = ev.pop()
        elif nslots == 0:
            scal *= alg.D
        else:
            assert nslots == 2, (cl, sl)
    ops, subs = [], []
    letter = {}
    li = iter(LETTERS)
    m0 = next(li)
    cur = m0
    for s in sl:
        nxt = next(li)
        if s[0] == 'M':
            ops.append(alg.M[s[1]])
            subs.append(cur + nxt)
        else:
            arr = alg.G if s[0] == 'G' else alg.GB
            r = f(s[1])
            if r in fixed:
                ops.append(arr[fixed[r]])
                subs.append(cur + nxt)
            else:
                if r not in letter:
                    letter[r] = next(li)
                ops.append(arr)
                subs.append(letter[r] + cur + nxt)
        cur = nxt
    if trace:
        last = subs[-1]
        subs[-1] = last[:-1] + m0
        res = np.einsum(','.join(subs) + '->', *ops, optimize='greedy')
    else:
        res = np.einsum(','.join(subs) + '->' + m0 + cur, *ops, optimize='greedy')
    return scal * res


def rnd(z):
    """exact rational from float (entries are small rationals)"""
    fr = Fraction(float(np.real(z))).limit_denominator(10 ** 6)
    assert abs(np.imag(z)) < 1e-9, z
    return sp.Rational(fr.numerator, fr.denominator)


# ---------------------------------------------------------------- diagrams: return coefficient C(D) (sympy) for a given D
def coef_line(alg, terms, ext, proj_label, chiral):
    """fermion-line function: result M = C * gamma^{proj} (P_R); returns C"""
    tot = 0
    for t in terms:
        r = evaluate(alg, t, ext)
        if r is None:
            continue
        c, M = r
        if proj_label is None:
            val = np.trace(M) / (alg.N / 2 if chiral else alg.N)
        else:
            val = np.trace(M @ alg.G[proj_label]) / (alg.N / 2 if chiral else alg.N)
        tot += c * rnd(val)
    return sp.expand(tot)


def coef_trace(alg, terms, ext, fac):
    tot = 0
    for t in terms:
        r = evaluate(alg, t, ext, trace=True)
        if r is None:
            continue
        c, v = r
        tot += c * rnd(v * fac * 4 / alg.N)   # normalise tr 1 = 4
    return sp.expand(tot)


def V(sch, lab):
    return slots(('B', lab), ('M', 'PR')) if sch == 'B' else slots(('G', lab))


def diagrams(alg, sch):
    out = {}
    ch = (sch == 'B')
    # self-energy, linear in p (p = e_0): S(k+p) -> pslash/A - 2 (k.p) kslash / A^2
    se = mul(V(sch, 'al'), slots(('G', 'p')), V(sch, 'be'), gprop('al', 'be')) + \
        mul(V(sch, 'al'), slots(('K',)), kfac('p', c=-2), V(sch, 'be'), gprop('al', 'be'))
    out['se'] = coef_line(alg, se, {'p': 0}, 0, ch)
    # abelian vertex at zero momenta
    va = mul(V(sch, 'al'), slots(('K',)), V(sch, 'mu'), slots(('K',)), V(sch, 'be'), gprop('al', 'be'))
    out['va'] = coef_line(alg, va, {'mu': 0}, 0, ch)
    # non-abelian vertex: V_al S(k) V_be D(al,a1) D(be,b1) V3(a1,k; b1,-k; mu,0)
    v3 = [(sp.Integer(2), [], ['mu'], [('a1', 'b1')]), (sp.Integer(-1), [], ['a1'], [('b1', 'mu')]),
          (sp.Integer(-1), [], ['b1'], [('mu', 'a1')])]
    vn = mul(V(sch, 'al'), slots(('K',)), V(sch, 'be'), gprop('al', 'a1'), gprop('be', 'b1'), v3)
    out['vn'] = coef_line(alg, vn, {'mu': 0}, 0, ch)
    # Rbar c psi: (P_R) S(k) V_nu k_rho D(rho,nu)
    pre = slots(('M', 'PR')) if ch else slots()
    rc = mul(pre, slots(('K',)), V(sch, 'nu'), kfac('rho'), gprop('rho', 'nu'))
    out['rc'] = coef_line(alg, rc, {}, None, ch)
    # gluon two-point, second order in p: Pi^{mu nu} = A p^2 delta + B p p ; trace factor: B even part, N 1/2
    fac = 1 if ch else sp.Rational(1, 2)
    gg = mul(V(sch, 'mu'), slots(('K',)), V(sch, 'nu'), slots(('K',)), kfac(c=-1)) + \
        mul(V(sch, 'mu'), slots(('K',)), V(sch, 'nu'), slots(('K',)), kfac('p', 'p', c=4)) + \
        mul(V(sch, 'mu'), slots(('K',)), V(sch, 'nu'), slots(('G', 'p')), kfac('p', c=-2))
    Agg = coef_trace(alg, gg, {'p': 0, 'mu': 1, 'nu': 1}, float(fac))
    ApB = coef_trace(alg, gg, {'p': 0, 'mu': 0, 'nu': 0}, float(fac))
    out['ggA'] = Agg
    out['ggB'] = sp.expand(ApB - Agg)
    # three-gluon, linear in momenta: Tr[V1 S(k) V2 S(k+p2) V3 S(k+p2+p3)], S(k+r) -> rslash/A - 2(k.r) kslash/A^2
    lin = lambda: [(sp.Integer(1), [('G', 'p')], [], []), (sp.Integer(-2), [('K',)], ['p'], [])]
    K0 = lambda: [(sp.Integer(1), [('K',)], [], [])]
    g3_p2 = mul(V(sch, 'm1'), K0(), V(sch, 'm2'), lin(), V(sch, 'm3'), K0()) + \
        mul(V(sch, 'm1'), K0(), V(sch, 'm2'), K0(), V(sch, 'm3'), lin())
    g3_p3 = mul(V(sch, 'm1'), K0(), V(sch, 'm2'), K0(), V(sch, 'm3'), lin())
    for nm, terms in (('g3p2', g3_p2), ('g3p3', g3_p3)):
        for st, ev in (('_12.3', (1, 1, 0)), ('_23.1', (0, 1, 1)), ('_13.2', (1, 0, 1))):
            out[nm + st] = coef_trace(alg, terms, {'p': 0, 'm1': ev[0], 'm2': ev[1], 'm3': ev[2]}, float(fac))
    # box, one colour ordering, zero momenta; pairings (12)(34), (13)(24), (14)(23)
    box = mul(V(sch, 'm1'), slots(('K',)), V(sch, 'm2'), slots(('K',)), V(sch, 'm3'), slots(('K',)), V(sch, 'm4'), slots(('K',)))
    for nm, ev in (('b1234', (0, 0, 1, 1)), ('b1324', (0, 1, 0, 1)), ('b1423', (0, 1, 1, 0))):
        out[nm] = coef_trace(alg, box, dict(zip(('m1', 'm2', 'm3', 'm4'), ev)), float(fac))
    return out


def fit(vals):
    """vals: {D: value}; value = sum_n P_n(D)/prod... was already divided; we fit a rational function
    num(D)/den(D) with den = D(D+2)(D+4) (max 3 pairs) by polynomial interpolation of value*den, verified on spare points"""
    Ds = sorted(vals)
    den = lambda x: x * (x + 2) * (x + 4)
    pts = [(D, sp.expand(vals[D] * den(D))) for D in Ds]
    use, spare = pts[:-2], pts[-2:]
    poly = sp.expand(sp.interpolate([(D, v) for D, v in use], DD)) if len(use) > 1 else use[0][1]
    for D, v in spare:
        assert sp.simplify(poly.subs(DD, D) - v) == 0, ('fit failed', D)
    return sp.together(poly / den(DD))


def main():
    Ds = list(range(4, 12))
    res = {'B': {}, 'N': {}}
    for D in Ds:
        alg = Alg(D)
        for sch in ('B', 'N'):
            res[sch][D] = diagrams(alg, sch)
        print('D =', D, 'done', flush=True)
    keys = list(res['B'][4].keys())
    final = {}
    for k in keys:
        CB = fit({D: res['B'][D][k] for D in Ds})
        CN = fit({D: res['N'][D][k] for D in Ds})
        at4 = sp.simplify((CB - CN).subs(DD, 4))
        pole = sp.factor(CN.subs(DD, 4))
        rat = sp.factor(-2 * sp.diff(CB - CN, DD).subs(DD, 4))
        final[k] = (pole, rat)
        print('%-6s B-N at D=4: %s   NDR pole coef: %-28s  B-N rational: %-28s  ratio: %s' %
              (k, at4, pole, rat, sp.factor(rat / pole) if pole != 0 else '-'))
    # ---- interpretation
    print()
    print('self-energy   ratio rational/pole (author: (1+2xi)/(3 xi)):', sp.factor(final['se'][1] / final['se'][0]))
    print('abelian vtx   ratio (author (7+5xi)/(6 xi)):', sp.factor(final['va'][1] / final['va'][0]))
    print('nonab. vtx    ratio (author (7+5xi)/6 / (3(1+xi)/2)):', sp.factor(final['vn'][1] / final['vn'][0]))
    print('Rbar c psi    ratio (author 1/2):', sp.factor(final['rc'][1] / final['rc'][0]))
    # C_A cancellation: normalise va pole to xi (C_2 - C_A/2) and vn pole to +-(3/2)(1+xi) C_A/2 with the sign that gives
    # the QCD vertex pole xi C_2 + (3+xi)/4 C_A
    C2, CA = sp.symbols('C_2 C_A')
    na = XI / final['va'][0]
    for sgn in (1, -1):
        nb = sgn * sp.Rational(3, 2) * (1 + XI) / final['vn'][0]
        pole = sp.factor(sp.expand(na * final['va'][0] * (C2 - CA / 2) + nb * final['vn'][0] * CA / 2))
        ratl = sp.factor(sp.expand(na * final['va'][1] * (C2 - CA / 2) + nb * final['vn'][1] * CA / 2))
        print('  vertex, relative sign %+d: NDR pole %s ; B-N rational %s' % (sgn, pole, ratl))
    # self-energy normalised to pole xi C_2
    ns = XI / final['se'][0]
    print('  self-energy normalised: pole xi, B-N', sp.factor(ns * final['se'][1]))
    # gluon: Pi = A p^2 delta + B p p ; T := A (coefficient of p^2 delta - p p is -B ... ) print raw
    for k in ('ggA', 'ggB'):
        print('  gluon', k, 'pole', final[k][0], 'rational', final[k][1])
    nrm = sp.Rational(2, 3) / final['ggA'][0]
    print('  gluon normalised to transverse pole 2/3: A-part rational %s ; B-part pole %s rational %s' %
          (nrm * final['ggA'][1], nrm * final['ggB'][0], nrm * final['ggB'][1]))
    print('  (transverse structure p^2 delta - p p: T = A-coefficient; N = A + B coefficient of p p)')
    T = nrm * final['ggA'][1]
    Nn = nrm * (final['ggA'][1] + final['ggB'][1])
    print('  gluon B-N: T = %s, N(coefficient of p p beyond transverse) = %s' % (T, Nn))
    # box: pole normalised to (2/3)(1,-2,1)
    nb = sp.Rational(2, 3) / final['b1234'][0]
    print('  box NDR pole (normalised):', [nb * final[k][0] for k in ('b1234', 'b1324', 'b1423')])
    print('  box B-N rational (same normalisation):', [nb * final[k][1] for k in ('b1234', 'b1324', 'b1423')])


if __name__ == '__main__':
    main()
