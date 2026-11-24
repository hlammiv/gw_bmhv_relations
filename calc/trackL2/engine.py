"""Track L2 engine (python-flint + sympy).  Port of the Track H/L Schwinger-parameter engine, written from the
algorithm description in calc/trackL/l_engine.wl, in invariant variables.

Conventions.  Minkowski (+,-,-,-), d = 4 - 2 eps, measure per loop d^dk/(i pi^(d/2)) * exp(eps gamma_E),
propagators 1/(-q^2); two-loop family q1 = k, q2 = k+p, q3 = l, q4 = l+p, q5 = k-l; one-loop family q1 = k, q2 = k+p.
External momentum p = (P,0,0,0) four-dimensional (phat = 0); results are evaluated at P = 1, so -p^2 = -1 and the
factor (-p^2)^(-loops*eps) is kept as exp(-loops*eps*L), L = ln(-p^2/mu^2).
Loop momenta are split as k = (k0, k_perp(3 dim), khat(-2 eps dim)).  Numerators are polynomials in
  k0, l0, a11 = kperp.kperp, a12 = kperp.lperp, a22 = lperp.lperp, h11 = khat.khat, h12, h22
(Minkowski products), plus P, xi, eps.  Wick contraction: <k_i^mu k_j^nu> = -(1/2)(A^-1)_ij g^{mu nu};
every 1/U shifts d -> d+2 and every x_i raises a_i; scalar integrals with positive indices in shifted dimension
are reduced by the triangle rule to Gamma functions.  All arithmetic is exact (rational functions of eps)."""
from flint import fmpq_mpoly_ctx, Ordering, fmpq, fmpq_poly
import sympy as sp
from math import factorial

NAMES = ['k0', 'l0', 'a11', 'a12', 'a22', 'h11', 'h12', 'h22', 'P', 'xi', 'eps', 'u', 'x1', 'x2', 'x3', 'x4', 'x5']
ctx = fmpq_mpoly_ctx.get(NAMES, Ordering.lex)
G = dict(zip(NAMES, ctx.gens()))
k0, l0, a11, a12, a22, h11, h12, h22, P, xi, eps, u, x1, x2, x3, x4, x5 = ctx.gens()
IX = {n: i for i, n in enumerate(NAMES)}
ZERO = ctx.from_dict({})
ONE = ZERO + 1


def D(f, *names):
    for n in names:
        f = f.derivative(IX[n])
    return f


def lap11(f, v, n):
    """g^{mu nu} d/dk^mu d/dk^nu on a function of (v11,v12,v22) = (k.k, k.l, l.l) in an n-dimensional subspace"""
    v11, v12, v22 = v
    return (2 * n * D(f, v11) + 4 * G[v11] * D(f, v11, v11) + 4 * G[v12] * D(f, v11, v12) + G[v22] * D(f, v12, v12))


def lap22(f, v, n):
    v11, v12, v22 = v
    return (2 * n * D(f, v22) + 4 * G[v22] * D(f, v22, v22) + 4 * G[v12] * D(f, v22, v12) + G[v11] * D(f, v12, v12))


def lap12(f, v, n):
    v11, v12, v22 = v
    return (n * D(f, v12) + 2 * G[v11] * D(f, v11, v12) + 4 * G[v12] * D(f, v11, v22) + G[v12] * D(f, v12, v12)
            + 2 * G[v22] * D(f, v12, v22))


AV = ('a11', 'a12', 'a22')
HV = ('h11', 'h12', 'h22')
NH = -2 * eps


def Lkk(f):
    return D(f, 'k0', 'k0') + lap11(f, AV, 3) + lap11(f, HV, NH)


def Lll(f):
    return D(f, 'l0', 'l0') + lap22(f, AV, 3) + lap22(f, HV, NH)


def Lkl(f):
    return D(f, 'k0', 'l0') + lap12(f, AV, 3) + lap12(f, HV, NH)


# ---------------------------------------------------------------- rational functions of eps
class Rat:
    __slots__ = ('n', 'd')

    def __init__(self, n, d=None, norm=True):
        if not isinstance(n, fmpq_poly):
            n = fmpq_poly([n])
        if d is None:
            d = fmpq_poly([1])
        elif not isinstance(d, fmpq_poly):
            d = fmpq_poly([d])
        if norm:
            if n == 0:
                d = fmpq_poly([1])
            else:
                g = n.gcd(d)
                if g.degree() > 0:
                    n = n // g
                    d = d // g
                lc = d[d.degree()]
                if lc != 1:
                    n = n / lc
                    d = d / lc
        self.n = n
        self.d = d

    def __add__(self, o):
        if self.d == o.d:
            return Rat(self.n + o.n, self.d)
        return Rat(self.n * o.d + o.n * self.d, self.d * o.d)

    def __sub__(self, o):
        return self + (-o)

    def __neg__(self):
        return Rat(-self.n, self.d, norm=False)

    def __mul__(self, o):
        if not isinstance(o, Rat):
            return Rat(self.n * o, self.d)
        return Rat(self.n * o.n, self.d * o.d)

    def __truediv__(self, o):
        return Rat(self.n * o.d, self.d * o.n)

    def iszero(self):
        return self.n == 0

    def laurent(self, order):
        """coefficients dict {power: fmpq} up to eps^order"""
        if self.n == 0:
            return {}
        dc = self.d.coeffs()
        v = 0
        while dc[v] == 0:
            v += 1
        dc = dc[v:]
        nc = self.n.coeffs()
        N = order + v + 1          # number of series terms of n/dred needed
        if N <= 0:
            return {}
        q = []
        for i in range(N):
            c = nc[i] if i < len(nc) else fmpq(0)
            for j in range(1, min(i, len(dc) - 1) + 1):
                c -= dc[j] * q[i - j]
            q.append(c / dc[0])
        return {i - v: q[i] for i in range(N) if q[i] != 0}


EPS = fmpq_poly([0, 1])
R0 = Rat(0)
R1 = Rat(1)


def lin(n, c):
    return fmpq_poly([n, c])


def gam(arg):
    """Gamma(n + c eps) = GG[c] * rational; returns (Rat, {c:1}) ; arg = (n,c)"""
    n, c = arg
    if c == 0:
        if n <= 0:
            raise ValueError('Gamma pole %s' % (arg,))
        return Rat(factorial(n - 1)), {}
    if n >= 1:
        p = fmpq_poly([1])
        for j in range(1, n):
            p = p * lin(j, c)
        return Rat(p), {c: 1}
    p = fmpq_poly([1])
    for j in range(n, 1):
        p = p * lin(j, c)
    return Rat(fmpq_poly([1]), p), {c: 1}


def g1(m, a, b):
    """one-loop G function in D = 4+2m-2eps; a, b = (n,c).  Returns (Rat, ggdict) or None if zero."""
    if (a[1] == 0 and a[0] <= 0) or (b[1] == 0 and b[0] <= 0):
        return None
    Dh = (2 + m, -1)
    num = [(a[0] + b[0] - Dh[0], a[1] + b[1] - Dh[1]), (Dh[0] - a[0], Dh[1] - a[1]), (Dh[0] - b[0], Dh[1] - b[1])]
    den = [a, b, (2 * Dh[0] - a[0] - b[0], 2 * Dh[1] - a[1] - b[1])]
    r = R1
    gg = {}
    for x in num:
        y, g = gam(x)
        r = r * y
        for c in g:
            gg[c] = gg.get(c, 0) + 1
    for x in den:
        y, g = gam(x)
        r = r / y
        for c in g:
            gg[c] = gg.get(c, 0) - 1
    gg = {c: e for c, e in gg.items() if e != 0}
    return r, gg


GGB = {'B0': {1: 1, -1: 2, -2: -1}, 'B1': {1: 2, -1: 4, -2: -2}, 'B2': {2: 1, -1: 3, -3: -1}}


def gmul(x, y, want):
    if x is None or y is None:
        return {}
    gg = dict(x[1])
    for c, e in y[1].items():
        gg[c] = gg.get(c, 0) + e
    gg = {c: e for c, e in gg.items() if e != 0}
    assert gg == GGB[want], (gg, want)
    return {want: x[0] * y[0]}


_F = {}


def Fval(m, a):
    """two-loop scalar integral, indices a (>=0), D = 4+2m-2eps, without (-p^2)^(D-sum a) and exp(2 eps gamma)"""
    key = (m, a)
    if key in _F:
        return _F[key]
    a1, a2, a3, a4, a5 = a
    I = lambda n: (n, 0)
    h = 2 + m
    if min(a) < 0:
        raise ValueError('negative index')
    if a5 == 0:
        r = gmul(g1(m, I(a1), I(a2)), g1(m, I(a3), I(a4)), 'B1')
    elif a1 == 0:
        r = gmul(g1(m, I(a2), I(a5)), g1(m, I(a3), (a4 + a2 + a5 - h, 1)), 'B2')
    elif a2 == 0:
        r = gmul(g1(m, I(a1), I(a5)), g1(m, (a3 + a1 + a5 - h, 1), I(a4)), 'B2')
    elif a3 == 0:
        r = gmul(g1(m, I(a4), I(a5)), g1(m, I(a1), (a2 + a4 + a5 - h, 1)), 'B2')
    elif a4 == 0:
        r = gmul(g1(m, I(a3), I(a5)), g1(m, (a1 + a3 + a5 - h, 1), I(a2)), 'B2')
    else:
        den = Rat(fmpq_poly([4 + 2 * m - a1 - a2 - 2 * a5, -2]))
        r = {}
        for coef, aa in ((a1, (a1 + 1, a2, a3, a4, a5 - 1)), (-a1, (a1 + 1, a2, a3 - 1, a4, a5)),
                         (a2, (a1, a2 + 1, a3, a4, a5 - 1)), (-a2, (a1, a2 + 1, a3, a4 - 1, a5))):
            for b, v in Fval(m, aa).items():
                r[b] = r.get(b, R0) + v * coef
        r = {b: v / den for b, v in r.items() if not v.iszero()}
    _F[key] = r
    return r


def poch(a, n):
    r = 1
    for j in range(n):
        r *= (a + j)
    return r


# ---------------------------------------------------------------- results
class Res:
    """sum over (basis, xi power) of Rat(eps)"""

    def __init__(self, d=None):
        self.d = d or {}

    def add_term(self, basis, j, r):
        key = (basis, j)
        v = self.d.get(key, R0) + r
        if v.iszero():
            self.d.pop(key, None)
        else:
            self.d[key] = v

    def __add__(self, o):
        if o == 0:
            return self
        r = Res(dict(self.d))
        for (b, j), v in o.d.items():
            r.add_term(b, j, v)
        return r

    __radd__ = __add__

    def __neg__(self):
        return Res({k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, f):
        """f: int/fmpq, Rat, or ring polynomial in xi, eps; or tuple (ringpoly, Rat)"""
        if isinstance(f, tuple):
            return (self * f[0]) * f[1]
        r = Res()
        if isinstance(f, Rat):
            for (b, j), v in self.d.items():
                r.add_term(b, j, v * f)
            return r
        if isinstance(f, (int, fmpq)):
            f = ONE * f
        for mon, c in f.terms():
            for i, e in enumerate(mon):
                assert e == 0 or NAMES[i] in ('xi', 'eps'), 'scalar factor may depend on xi, eps only'
            jx, je = mon[IX['xi']], mon[IX['eps']]
            fac = Rat(fmpq_poly([0] * je + [c]))
            for (b, j), v in self.d.items():
                r.add_term(b, j + jx, v * fac)
        return r

    __rmul__ = __mul__

    def series(self, order=0):
        """sympy expression: Laurent series through eps^order, in eps, L, xi, pi, z3"""
        tot = 0
        for (b, j), v in self.d.items():
            la = v.laurent(order + 0)
            if not la:
                continue
            vmin = min(la)
            bs = bseries(b, order - vmin)
            for pw, c in la.items():
                for n in range(0, order - pw + 1):
                    tot += sp.Rational(int(c.p), int(c.q)) * bs[n] * sE ** (pw + n) * sXi ** j
        return sp.expand(tot)


sE, sL, sXi, z3, z5, z7, z9 = sp.symbols('eps L xi z3 z5 z7 z9')
_zeta = {2: sp.pi ** 2 / 6, 3: z3, 4: sp.pi ** 4 / 90, 5: z5, 6: sp.pi ** 6 / 945, 7: z7, 8: sp.pi ** 8 / 9450, 9: z9,
         10: sp.pi ** 10 / 93555}
NMAX = 10
_BS = {}


def bseries(b, n):
    """coefficients c_0..c_n of B_b * exp(loops*eps*gamma) * exp(-loops*eps*L)"""
    assert n <= NMAX, 'increase NMAX (%d needed)' % n
    if b not in _BS:
        if b == 'B0':
            ex = sum(_zeta[k] / k * sE ** k * ((-1) ** k + 2 - 2 ** k) for k in range(2, NMAX + 1)) - sE * sL
        elif b == 'B1':
            ex = 2 * sum(_zeta[k] / k * sE ** k * ((-1) ** k + 2 - 2 ** k) for k in range(2, NMAX + 1)) - 2 * sE * sL
        else:
            ex = sum(_zeta[k] / k * sE ** k * ((-2) ** k + 3 - 3 ** k) for k in range(2, NMAX + 1)) - 2 * sE * sL
        # exp series truncated
        ser = [sp.Integer(1)] + [sp.Integer(0)] * NMAX
        exc = [sp.expand(ex).coeff(sE, i) for i in range(NMAX + 1)]
        # exp via recurrence: n c_n = sum_{k=1}^n k e_k c_{n-k}
        for n_ in range(1, NMAX + 1):
            ser[n_] = sp.expand(sum(k * exc[k] * ser[n_ - k] for k in range(1, n_ + 1)) / n_)
        _BS[b] = ser
    return _BS[b]


# ---------------------------------------------------------------- Wick contraction and integration
def _exp_op(num, O):
    cur = num
    tot = num
    j = 1
    while not cur.is_zero():
        cur = O(cur) / j
        tot = tot + cur
        j += 1
    return tot


def _compose(f, sub):
    args = [sub.get(n, G[n]) for n in NAMES]
    return f.compose(*args)


def wick2(num, a):
    """two-loop integral of num/(D1^a1...D5^a5); returns Res"""
    a = tuple(a)
    if num.is_zero():
        return Res()
    xs = [x1, x2, x3, x4, x5]
    on = [xs[i] if a[i] > 0 else ZERO for i in range(5)]
    A11 = on[2] + on[3] + on[4]
    A12 = on[4]
    A22 = on[0] + on[1] + on[4]
    b1, b2 = on[1], on[3]

    def O(f):
        r = ZERO
        if not A11.is_zero():
            r = r + A11 * Lkk(f)
        if not A12.is_zero():
            r = r + 2 * A12 * Lkl(f)
        if not A22.is_zero():
            r = r + A22 * Lll(f)
        return r * u * fmpq(-1, 4)

    tot = _exp_op(num, O)
    mk = -u * (A11 * b1 + A12 * b2) * P
    ml = -u * (A12 * b1 + A22 * b2) * P
    poly = _compose(tot, {'k0': mk, 'l0': ml, 'a11': ZERO, 'a12': ZERO, 'a22': ZERO, 'h11': ZERO, 'h12': ZERO, 'h22': ZERO, 'P': ONE})
    res = Res()
    for mon, c in poly.terms():
        m = mon[IX['u']]
        n = mon[IX['x1']:IX['x1'] + 5]
        aa = tuple(a[i] + n[i] for i in range(5))
        pf = c
        for i in range(5):
            pf = pf * poch(a[i], n[i])
        if (4 + 2 * m - sum(aa)) % 2:
            pf = -pf
        fac = Rat(fmpq_poly([0] * mon[IX['eps']] + [pf]))
        for b, v in Fval(m, aa).items():
            res.add_term(b, mon[IX['xi']], v * fac)
    return res


def wick1(num, a):
    """one-loop integral of num/(D1^a1 D2^a2), numerator in k0, a11, h11 (and P, xi, eps); returns Res"""
    a = tuple(a)[:2]
    if num.is_zero():
        return Res()

    def O(f):
        return Lkk(f) * u * fmpq(-1, 4)

    tot = _exp_op(num, O)
    poly = _compose(tot, {'k0': -u * x2 * P, 'a11': ZERO, 'h11': ZERO, 'P': ONE})
    res = Res()
    for mon, c in poly.terms():
        for nm in ('l0', 'a12', 'a22', 'h12', 'h22', 'x3', 'x4', 'x5'):
            assert mon[IX[nm]] == 0, 'one-loop numerator contains ' + nm
        m = mon[IX['u']]
        n = (mon[IX['x1']], mon[IX['x2']])
        aa = (a[0] + n[0], a[1] + n[1])
        g = g1(m, (aa[0], 0), (aa[1], 0))
        if g is None:
            continue
        assert g[1] == GGB['B0']
        pf = c * poch(a[0], n[0]) * poch(a[1], n[1])
        if (2 + m - sum(aa)) % 2:
            pf = -pf
        res.add_term('B0', mon[IX['xi']], g[0] * Rat(fmpq_poly([0] * mon[IX['eps']] + [pf])))
    return res


def show(x, order=0):
    """pretty series: collect in eps, L"""
    if isinstance(x, Res):
        x = x.series(order)
    x = sp.expand(x)
    return sp.collect(x, [sE, sL], sp.factor)
