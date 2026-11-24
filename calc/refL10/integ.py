"""refL10 integration: exact nested one-loop integration (no eta expansion, no hat-moment tables).
inner fermion loop: Davydychev tensor formula projected on the barred subspace (g -> gbar, k -> kbar);
outer loop: kbar^2 moments over the O(d-1) orbit fixing p (Beta moments), then one-loop G(a,b) with
non-integer a.  Gamma functions kept exact as (rational in ep) x common base, base expanded at the end."""
import itertools
from functools import lru_cache
import sympy as sp

ep = sp.Symbol('ep')
d = 4 - 2 * ep
KBB, KBP, LBB, LBK, LBP, KHH, PP, mh, Dk, Dq, X = sp.symbols('KBB KBP LBB LBK LBP KHH PP mh Dk Dq X')


def gratio(N, c):
    """Gamma(N + c ep) / Gamma(1 + c ep) as rational function of ep (N integer)"""
    r = sp.Integer(1)
    if N >= 1:
        for i in range(1, N):
            r *= (i + c * ep)
    else:
        for i in range(N, 1):
            r /= (i + c * ep)
    return r


def gam(arg):
    """arg = N + c*ep  ->  (N, c)"""
    arg = sp.expand(arg)
    c = arg.coeff(ep)
    N = arg - c * ep
    assert N.is_integer and c.is_rational, arg
    return int(N), c


def gr(arg):
    N, c = gam(arg)
    return gratio(N, c)


def inv_gamma_zero(arg):
    """True if 1/Gamma(arg) vanishes identically (non-positive integer, no ep)"""
    N, c = gam(arg)
    return c == 0 and N <= 0


PH = {}   # placeholder symbol -> rational function of ep


def ph(name, val):
    s_ = sp.Symbol(name)
    PH[s_] = val
    return s_


@lru_cache(None)
def c_inner(n, j, a, b):
    return ph('C_%d_%d_%d_%d' % (n, j, a, b), c_inner_val(n, j, a, b))


def c_inner_val(n, j, a, b):
    """Davydychev coefficient over the base Gamma(1-ep)^2 Gamma(1+ep)/Gamma(1-2ep) (a,b integers >= 1)"""
    num = gr(d / 2 - a + n - j) * gr(d / 2 - b + j) * gr(a + b - d / 2 - j)
    den = sp.gamma(a) * sp.gamma(b) * gr(d - a - b + n)
    return sp.cancel(num / den)


@lru_cache(None)
def G_outer(alpha, beta, sigma):
    """e^{g ep} int d^dk/(i pi^{d/2}) Dk^alpha Dq^beta (-Dk)^{-sigma ep}, -p^2 = 1, Minkowski Dk = k^2;
    = (-1)^{alpha+beta} G(a = -alpha + sigma ep, b = -beta).  Returned over the base
    sigma=0: Gamma(1-ep)^2 Gamma(1+ep)/Gamma(1-2ep);  sigma=1: Gamma(1-2ep)Gamma(1-ep)Gamma(1+2ep)/(Gamma(1+ep)Gamma(1-3ep))"""
    a = -alpha + sigma * ep
    b = sp.Integer(-beta)
    if inv_gamma_zero(a) or inv_gamma_zero(b):
        return sp.Integer(0)
    num = gr(d / 2 - a) * gr(d / 2 - b) * gr(a + b - d / 2)
    den = gr(a) * gr(b) * gr(d - a - b)
    return ph('G_%d_%d_%d' % (-alpha, -beta, sigma), sp.cancel(sp.Integer(-1) ** (alpha + beta) * num / den))


def pairings_sum(slots, j, Kvec, trace=4, dot=None):
    """contract {g^j K^{n-2j}} (symmetrised, each distinct term once) with the slots.
    slots: list of ('G', partner) | ('V', vec) where vec in {'kb','p'}; Kvec = (sign, 'kb')"""
    n = len(slots)
    sgn = Kvec
    if dot is None:
        dot = {('kb', 'kb'): KBB, ('kb', 'p'): KBP, ('p', 'kb'): KBP, ('p', 'p'): PP}
    total = sp.Integer(0)
    idx = list(range(n))

    def pairsets(rest, j):
        if j == 0:
            yield []
            return
        if len(rest) < 2 * j:
            return
        first = rest[0]
        # either first is paired
        for t in range(1, len(rest)):
            for ps in pairsets(rest[1:t] + rest[t + 1:], j - 1):
                yield [(first, rest[t])] + ps
        # or first unpaired
        for ps in pairsets(rest[1:], j):
            yield ps

    for ps in pairsets(idx, j):
        f2 = {}
        for x, y in ps:
            f2[x] = ('S', y); f2[y] = ('S', x)
        for x in idx:
            if x not in f2:
                f2[x] = ('K',)
        # traverse components; each slot has edge1 (slots[x]) and edge2 (f2[x])
        seen = set()
        val = sp.Integer(1)
        for x0 in idx:
            if x0 in seen:
                continue
            def walk(x, use):
                while True:
                    seen.add(x)
                    e = slots[x] if use == 1 else f2[x]
                    if use == 1 and e[0] == 'V':
                        return ('vec', e[1], 1)
                    if use == 2 and e[0] == 'K':
                        return ('vec', 'kb', sgn)
                    y = e[1]
                    if y == x0:
                        return ('cycle',)
                    x, use = y, 3 - use
            r1 = walk(x0, 1)
            if r1[0] == 'cycle':
                val *= trace
                continue
            r2 = walk(x0, 2)
            assert r2[0] == 'vec'
            val *= r1[2] * r2[2] * dot[(r1[1], r2[1])]
        total += val
    return total


@lru_cache(None)
def inner_mono(A, B, C, a, b, sigma):
    """e^{g ep} int d^dl/(i pi^{d/2}) LBB^A LBK^B LBP^C / ((l^2)^a ((l - sigma k)^2)^b), Minkowski.
    Returns polynomial in KBB, KBP, PP, Dk times X (= (-k^2)^{-ep}), over the inner base."""
    slots = []
    for i in range(A):
        s0 = len(slots)
        slots += [('G', s0 + 1), ('G', s0)]
    slots += [('V', 'kb')] * B + [('V', 'p')] * C
    n = len(slots)
    res = sp.Integer(0)
    for j in range(n // 2 + 1):
        S = pairings_sum(slots, j, sigma)
        if S == 0:
            continue
        powk = 2 - a - b + j            # (-Dk)^{powk - ep}
        res += (-sp.Rational(1, 2)) ** j * c_inner(n, j, a, b) * S * (-Dk) ** powk
    return sp.expand(sp.Integer(-1) ** (a + b) * res * X)


def to_poly(expr, gens):
    return sp.Poly(sp.expand(expr), *gens)


def do_inner(E, a, b, sigma):
    P = to_poly(E, (LBB, LBK, LBP))
    out = sp.Integer(0)
    for (A, B, C), c in P.terms():
        out += c * inner_mono(A, B, C, a, b, sigma)
    return sp.expand(out)


@lru_cache(None)
def R(j):
    Dp = d - 1
    r = sp.Integer(1)
    for i in range(j):
        r *= (3 + 2 * i) / (Dp + 2 * i)
    return ph('R_%d' % j, r)


def do_outer(E, s, sigma):
    """E polynomial in KBB, KBP, KHH, PP, Dk (any integer powers), Dq, X^sigma.  Returns sum over base."""
    E = sp.expand(E.subs(KHH, Dk - KBB))
    P = to_poly(E, (KBB,))
    out = sp.Integer(0)
    for (J,), c in P.terms():
        mom = sp.Integer(0)
        for j in range(J + 1):
            mom += sp.binomial(J, j) * (KBP ** 2 / PP) ** (J - j) * R(j) * (Dk - KBP ** 2 / PP) ** j
        out += c * mom
    out = sp.expand(out.subs(PP, -1))
    if out.has(KBP):
        assert s != 0
        out = sp.expand(out.subs(KBP, s * (Dq - Dk + 1) / 2))   # (k + s p)^2 = k^2 + 2 s k.p + p^2, p^2 = -1
    out = out.subs(X, 1)
    NS = 12
    P = sp.Poly(sp.expand(out * Dk ** NS * Dq ** NS), Dk, Dq, domain='EX')
    res = sp.Integer(0)
    for (i, j), c in P.terms():
        res += c * G_outer(i - NS, j - NS, sigma)
    return res


def base_series(nloop, order):
    """e^{n g ep} x base Gammas (n = nloop), series to ep^order"""
    g = sp.gamma
    if nloop == 1:
        B = sp.exp(sp.EulerGamma * ep) * g(1 - ep) ** 2 * g(1 + ep) / g(1 - 2 * ep)
    else:
        B = sp.exp(2 * sp.EulerGamma * ep) * (g(1 - ep) ** 2 * g(1 + ep) / g(1 - 2 * ep)) * \
            (g(1 - 2 * ep) * g(1 - ep) * g(1 + 2 * ep) / (g(1 + ep) * g(1 - 3 * ep)))
    return sp.series(B, ep, 0, order + 1).removeO()


def laurent_rat(val, lo=-4, hi=4):
    """Laurent coefficients {k: c} of a rational function of ep with numeric coefficients, k in [lo, hi]"""
    num, den = sp.fraction(sp.cancel(sp.together(val)))
    dc = sp.Poly(den, ep).all_coeffs()[::-1]
    k0 = next(i for i, c in enumerate(dc) if c != 0)
    D = dc[k0:]
    nc = sp.Poly(num, ep).all_coeffs()[::-1]
    n = hi - lo + 8
    inv = [sp.Integer(1) / D[0]]
    for m in range(1, n):
        inv.append(-sum(D[i] * inv[m - i] for i in range(1, min(m, len(D) - 1) + 1)) / D[0])
    out = {}
    for i, c in enumerate(nc):
        if c == 0:
            continue
        for j, v in enumerate(inv):
            k = i + j - k0
            if lo <= k <= hi:
                out[k] = out.get(k, 0) + c * v
    return out


def lmul(A, B, hi):
    out = {}
    for i, a in A.items():
        for j, b in B.items():
            if i + j <= hi:
                out[i + j] = out.get(i + j, 0) + a * b
    return out


def laurent_eval(expr, hi):
    """expr: polynomial in placeholder symbols with coefficients Laurent-polynomial in ep. Returns {k: coeff}."""
    syms = sorted([s_ for s_ in expr.free_symbols if s_ in PH], key=str)
    P = sp.Poly(sp.expand(expr), *syms, domain='EX') if syms else None
    cache = {s_: laurent_rat(PH[s_]) for s_ in syms}
    out = {}
    terms = P.terms() if P is not None else [((), expr)]
    for mon, c in terms:
        c = sp.expand(sp.sympify(c.as_expr() if hasattr(c, 'as_expr') else c) * ep ** 6)
        cp = sp.Poly(c, ep)
        S = {m[0] - 6: v for m, v in cp.terms()}
        for s_, e in zip(syms, mon):
            for _ in range(e):
                S = lmul(S, cache[s_], hi)
        for k, v in S.items():
            out[k] = out.get(k, 0) + v
    return {k: sp.expand(v) for k, v in out.items()}


def rebuild_PH(expr):
    """re-create placeholder values from their names (for expressions loaded from pickles)"""
    for s_ in expr.free_symbols:
        n = str(s_)
        if n.startswith('C_'):
            a = list(map(int, n.split('_')[1:]))
            PH[s_] = c_inner_val(*a)
        elif n.startswith('R_'):
            R.cache_clear() if False else None
            j = int(n.split('_')[1]); Dp = d - 1; r = sp.Integer(1)
            for i in range(j):
                r *= (3 + 2 * i) / (Dp + 2 * i)
            PH[s_] = r
        elif n.startswith('G_'):
            a, b, sg = map(int, n.split('_')[1:])
            G_outer.cache_clear()
            G_outer(-a, -b, sg)
