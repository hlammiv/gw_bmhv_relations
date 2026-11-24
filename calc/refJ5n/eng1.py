"""Referee J5n: own ONE-LOOP analytic engine with exactly dressed gluon lines (no FORM, no Forcer, no worker code).
Euclidean rules (derived in the report):
  gluon  D_{mn}(q) = (g - c q q/q^2)/q^2, c = 1 - xi ;  ghost 1/q^2 ;
  3g     i g f^{abc} [g_mn (k1-k2)_r + g_nr (k2-k3)_m + g_rm (k3-k1)_n]  (all momenta incoming) ;
  ghost  i g f^{abc} P_m (a = cbar leg, b = gluon, c = c leg, P = momentum flowing OUT along the cbar leg) ;
  Gamma = S - sum(graphs);  T = 1 - P.M/p^2,  Gt = 1 - M/p^2,  V = 1 + p.M/(tree).
  loop: g^2 int d^dk/(2pi)^d  ->  a * e^{ep gamma} int d^dk/pi^{d/2}  (MSbar, mu = 1).
Insertions on a gluon line of momentum q (BMHV = 'B', NDR = 'N'):
  X_b(B) = -a S2 G11 (q^2)^-ep [(2-d) qb qb + gb (d/2 qb^2 + qh^2)]/(d-1)        (own trace, own tensor integrals)
  X_b(N) = -a S2 G11 (q^2)^-ep (d-2) (q^2 g - q q)/(d-1)
  X_s(B) = -S_ct'' = a S2 [ (2/(3ep) - 5/6)(qb^2 gb - qb qb) + qh^2 gb/(3ep) + qb^2 gb/3 ]   (BM 2004.14398 (eq. SingularCT, FiniteCT1Loop))
  X_s(N) = a S2 (2/(3ep)) (q^2 g - q q)
  3s(B)  = a S2 (-2/(3ep) + 1/6) x (barred 3g rule);   3s(N) = a S2 (-2/(3ep)) x 3g rule
Integrals: one loop, lines k (power al) and k-p (power be), p^2 = 1, p four-dimensional:
  khat^{2m} -> ((d-4)/2)_m/((d-1)/2)_m (k^2 - (k.p)^2)^m ;  k.p = (k^2 + 1 - (k-p)^2)/2 ;
  int 1/(k^2)^al ((k-p)^2)^be = G(al,be) = e^{ep g} Gam(al+be-d/2)Gam(d/2-al)Gam(d/2-be)/(Gam(al)Gam(be)Gam(d-al-be)).
"""
import sympy as sp, itertools, functools
ep, xi, L = sp.symbols('ep xi L')
z2, z3, z4, z5 = sp.symbols('z2 z3 z4 z5')
K2, P2, KH = sp.symbols('K2 P2 KH')
d = 4 - 2 * ep
c = 1 - xi
CA, C2, S2 = sp.symbols('CA C2 S2')
NEXP = 6   # order of eps expansion kept in Gamma series

# ---------------- tensors ----------------
# vectors: dict name->coef, names 'k','kb','p' (kb = barred k; p is 4-dim)
BAR = {'k': 'kb', 'kb': 'kb', 'p': 'p'}
def dot1(n1, n2):
    s = {n1, n2}
    if s == {'p'}: return sp.Integer(1)
    if 'p' in s: return (K2 + 1 - P2) / 2
    if s == {'k'}: return K2
    return K2 - KH   # k.kb, kb.kb


class T:
    """sum of terms coef * factors ; factor = ('g',i,j) | ('b',i,j) | ('v',name,i)"""
    def __init__(self, terms=None):
        self.t = terms or []
    def __mul__(self, o):
        if not isinstance(o, T):
            return T([(cf * o, f) for cf, f in self.t])
        return T([(c1 * c2, f1 + f2) for c1, f1 in self.t for c2, f2 in o.t])
    __rmul__ = __mul__
    def __add__(self, o):
        return T(self.t + o.t)
    def __neg__(self):
        return self * (-1)
    def __sub__(self, o):
        return self + (-o)


def vec(v, i):
    """v: dict name->coef"""
    return T([(cf, [('v', n, i)]) for n, cf in v.items() if cf != 0])
def met(i, j, kind='g'):
    return T([(sp.Integer(1), [(kind, i, j)])])
def barv(v):
    out = {}
    for n, cf in v.items():
        out[BAR[n]] = out.get(BAR[n], 0) + cf
    return out


def contract_term(cf, fac):
    fac = list(fac)
    changed = True
    while changed:
        changed = False
        # count index occurrences
        occ = {}
        for n, f in enumerate(fac):
            idx = [f[1], f[2]] if f[0] in 'gb' else [f[2]]
            for i in idx:
                occ.setdefault(i, []).append(n)
        for i, lst in occ.items():
            if len(lst) == 1:
                continue
            assert len(lst) == 2, (i, fac)
            n1, n2 = lst
            if n1 == n2:   # trace of metric
                f = fac[n1]
                cf = cf * (d if f[0] == 'g' else 4)
                fac.pop(n1)
                changed = True
                break
            f1, f2 = fac[n1], fac[n2]
            new = None
            if f1[0] == 'v' and f2[0] == 'v':
                cf = cf * dot1(f1[1], f2[1])
                new = []
            else:
                if f1[0] == 'v':
                    f1, f2 = f2, f1
                # f1 is a metric
                o = f1[2] if f1[1] == i else f1[1]
                if f2[0] == 'v':
                    nm = f2[1] if f1[0] == 'g' else BAR[f2[1]]
                    new = [('v', nm, o)]
                else:
                    o2 = f2[2] if f2[1] == i else f2[1]
                    kind = 'g' if (f1[0] == 'g' and f2[0] == 'g') else 'b'
                    new = [(kind, o, o2)]
            fac = [f for n, f in enumerate(fac) if n not in (n1, n2)] + new
            changed = True
            break
    assert not fac, fac
    return cf


def scalar(t):
    return sp.expand(sum(contract_term(cf, f) for cf, f in t.t))


_ic = [0]
def idx():
    _ic[0] += 1
    return 'i%d' % _ic[0]


# ---------------- Feynman-rule pieces ----------------
def V3(m, n, r, k1, k2, k3, bar=False):
    """3g Lorentz structure (no i g f): g_mn (k1-k2)_r + g_nr (k2-k3)_m + g_rm (k3-k1)_n ; k's dicts"""
    def sub(x, y):
        o = dict(x)
        for kk, v in y.items(): o[kk] = o.get(kk, 0) - v
        return o
    kind = 'b' if bar else 'g'
    f = (lambda v: barv(v)) if bar else (lambda v: v)
    return (met(m, n, kind) * vec(f(sub(k1, k2)), r) + met(n, r, kind) * vec(f(sub(k2, k3)), m)
            + met(r, m, kind) * vec(f(sub(k3, k1)), n))


def line_tensor(q, ins, scheme, m, n, tag='1'):
    """dressed gluon line D X D X ... D from index m to n, momentum q (dict), insertions ins (tuple of 'b'/'s').
    returns (T, power shift info): the tensor with explicit 1/q^2 powers kept as symbol QQ^-1 via factor list.
    We return T whose coefficients contain Q2sym**(-n) and G11 factors; Q2sym substituted by caller."""
    qb = barv(q)
    Q2 = sp.Symbol('QQ'+tag); QB2 = sp.Symbol('QB'+tag); QH = Q2 - QB2; IQ = sp.Symbol('IQ'+tag)
    def D(i, j):
        return (met(i, j) - vec(q, i) * vec(q, j) * (c * IQ)) * IQ
    def X(i, j, t):
        if scheme == 'B':
            if t == 'b':
                return (vec(qb, i) * vec(qb, j) * (2 - d) + met(i, j, 'b') * (d / 2 * QB2 + QH)) * (-S2 * sp.Symbol('G11') * sp.Symbol('QE'+tag) / (d - 1))
            return ((met(i, j, 'b') * QB2 - vec(qb, i) * vec(qb, j)) * (sp.Rational(2, 3) / ep - sp.Rational(5, 6))
                    + met(i, j, 'b') * (QH / (3 * ep) + QB2 / 3)) * S2
        else:
            if t == 'b':
                return (met(i, j) * Q2 - vec(q, i) * vec(q, j)) * (-S2 * sp.Symbol('G11') * sp.Symbol('QE'+tag) * (d - 2) / (d - 1))
            return (met(i, j) * Q2 - vec(q, i) * vec(q, j)) * (S2 * sp.Rational(2, 3) / ep)
    ids = [m] + [idx() for _ in range(2 * len(ins))] + [n]
    t = D(ids[0], ids[1])
    for s, tp in enumerate(ins):
        t = t * X(ids[2 * s + 1], ids[2 * s + 2], tp) * D(ids[2 * s + 2], ids[2 * s + 3])
    return t


# ---------------- integration ----------------
def lgam_series(m):
    """series of ln Gamma(1 + m ep) without the -gamma m ep term (gamma cancels against e^{ep gamma} per loop: checked)"""
    zs = {2: z2, 3: z3, 4: z4, 5: z5}
    return sum((-1) ** k * zs[k] * (m * ep) ** k / k for k in range(2, NEXP))

@functools.lru_cache(maxsize=None)
def gam(n, m):
    """Gamma(n + m ep) = R(ep) * Gamma(1 + m ep); returns (R, m)"""
    x = m * ep
    if n >= 1:
        R = sp.Integer(1)
        for j in range(1, n): R *= (j + x)
    else:
        # Gamma(n+x) = Gamma(1+x)/[x (x-1) ... (x+n)]  ... n<=0
        R = sp.Integer(1)
        for j in range(n, 1):
            R /= (j + x)
    return R


@functools.lru_cache(maxsize=None)
def G(a0, a1, b0, b1):
    """G(al,be) with al = a0 + a1 ep, be = b0 + b1 ep; returns (rational R, list of (m, sign)) """
    # Gamma(al+be-d/2) Gamma(d/2-al) Gamma(d/2-be) / (Gamma(al) Gamma(be) Gamma(d-al-be))
    args_num = [(a0 + b0 - 2, a1 + b1 + 1), (2 - a0, -1 - a1), (2 - b0, -1 - b1)]
    args_den = [(a0, a1), (b0, b1), (4 - a0 - b0, -2 - a1 - b1)]
    # zero from 1/Gamma(nonpositive integer)
    for n_, m_ in args_den:
        if m_ == 0 and n_ <= 0:
            return None
    R = sp.Integer(1)
    ms = []
    for n_, m_ in args_num:
        if m_ == 0:
            assert n_ >= 1, 'singular Gamma'
            R *= sp.factorial(n_ - 1)
        else:
            R *= gam(n_, m_); ms.append((m_, 1))
    for n_, m_ in args_den:
        if m_ == 0:
            R /= sp.factorial(n_ - 1)
        else:
            R /= gam(n_, m_); ms.append((m_, -1))
    return sp.together(R), tuple(ms)


def poch(x, m):
    r = sp.Integer(1)
    for j in range(m): r *= (x + j)
    return r


def integrate_groups(expr, al, be):
    expr = sp.expand(expr)
    KP = (K2 + 1 - P2) / 2
    poly = sp.Poly(expr, KH)
    tot = 0
    for (m,), cf in poly.terms():
        w = poch((d - 4) / 2, m) / poch((d - 1) / 2, m)
        tot += cf * w * (K2 - KP ** 2) ** m
    tot = sp.expand(tot)
    poly = sp.Poly(tot, K2, P2)
    groups = {}
    for (i, j), cf in poly.terms():
        g = G(al[0] - i, al[1], be[0] - j, be[1])
        if g is None:
            continue
        R, ms = g
        assert sum(s * m for m, s in ms) == 1, ms
        groups[ms] = groups.get(ms, 0) + cf * R
    return groups


def integrate(expr, al, be, nloops, order=0):
    """expr: polynomial in K2, P2, KH (coefs in xi, ep, G11, S2...), times 1/(K2^al P2^be),
    al = (a0,a1), be = (b0,b1). Returns Laurent expansion in ep to O(ep^order) including e^{-nloops ep L}."""
    expr = sp.expand(expr)
    # hat moments
    KP = (K2 + 1 - P2) / 2
    poly = sp.Poly(expr, KH)
    tot = 0
    for (m,), cf in poly.terms():
        w = poch((d - 4) / 2, m) / poch((d - 1) / 2, m)
        tot += cf * w * (K2 - KP ** 2) ** m
    tot = sp.expand(tot)
    poly = sp.Poly(tot, K2, P2)
    res = 0
    groups = {}
    for (i, j), cf in poly.terms():
        g = G(al[0] - i, al[1], be[0] - j, be[1])
        if g is None:
            continue
        R, ms = g
        groups.setdefault(ms, 0)
        groups[ms] += cf * R
    for ms, cf in groups.items():
        lg = sum(s * lgam_series(m) for m, s in ms)
        # gamma_E check: sum s*m must be -1 per loop (one loop here)  -> e^{ep gamma} cancels
        assert sum(s * m for m, s in ms) == 1, ms
        res += cf * sp.exp(lg)
    return res


def laurent(e, nmin, nmax):
    e = sp.series(e, ep, 0, nmax + 1).removeO()
    return sp.expand(e)


# ---------------- fast truncated Laurent series ----------------
def tser(e, N):
    """Laurent series of a rational function e of ep (coefs may contain other symbols), through ep^N; dict k->coef"""
    num, den = sp.fraction(sp.together(sp.expand(e)) if not isinstance(e, sp.Integer) else e)
    pn = sp.Poly(sp.expand(num), ep); pd = sp.Poly(sp.expand(den), ep)
    dn = {m[0]: c for m, c in pd.terms()}
    k0 = min(dn)
    d0 = dn[k0]
    # 1/den = ep^-k0 / d0 * 1/(1 + sum_{j>0} (dn[k0+j]/d0) ep^j)
    nn = {m[0]: c for m, c in pn.terms()}
    lo = min(nn) - k0
    M = N - lo
    if M < 0:
        return {}
    u = [sp.Integer(0)] * (M + 1)
    for j in range(1, M + 1):
        u[j] = sp.cancel(dn.get(k0 + j, 0) / d0)
    inv = [sp.Integer(0)] * (M + 1); inv[0] = sp.Integer(1)
    for n in range(1, M + 1):
        inv[n] = sp.expand(-sum(u[j] * inv[n - j] for j in range(1, n + 1)))
    out = {}
    for a_, ca in nn.items():
        for n in range(M + 1):
            k = a_ - k0 + n
            if k <= N:
                out[k] = out.get(k, 0) + ca * inv[n] / d0
    return {k: sp.expand(v) for k, v in out.items()}


def smul(A, B, N):
    out = {}
    for i, x in A.items():
        for j, y in B.items():
            if i + j <= N:
                out[i + j] = out.get(i + j, 0) + x * y
    return {k: sp.expand(v) for k, v in out.items()}


def sexp(poly_in_ep_no_const, N):
    """exp(f), f = polynomial in ep starting at ep^1 (dict)"""
    f = {k: v for k, v in poly_in_ep_no_const.items() if k >= 1 and v != 0}
    out = {0: sp.Integer(1)}
    term = {0: sp.Integer(1)}
    for n in range(1, N + 1):
        term = smul(term, f, N)
        term = {k: v / n for k, v in term.items()}
        for k, v in term.items(): out[k] = out.get(k, 0) + v
    return out


def todict(e):
    p = sp.Poly(sp.expand(e), ep)
    return {m[0]: c for m, c in p.terms()}
