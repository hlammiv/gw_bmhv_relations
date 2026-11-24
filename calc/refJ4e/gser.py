"""Referee J4e: exact Laurent series of products of Gamma functions with arguments n + a*ep (n integer,
a rational), times e^{k ep gamma_E}.  Gamma(n + x) = Gamma(1 + x) * rational(x);
log Gamma(1+x) = -gE x + sum_{m>=2} (-1)^m zeta(m) x^m / m.  The gE terms are kept as a symbol gE (they must cancel
against the explicit e^{ep gE}); zeta values as symbols z2, z3, ...  Fast: rational parts by Fraction power series,
the Gamma(1+x) products cached by their power sums."""
import sympy as sp
from fractions import Fraction
from functools import lru_cache
ep = sp.Symbol('ep')
gE = sp.Symbol('gE')


def series_trunc(e, order):
    """truncate a Laurent polynomial in ep at ep^order"""
    e = sp.expand(e)
    out = 0
    for t in sp.Add.make_args(e):
        k = 0
        for f in sp.Mul.make_args(t):
            if f == ep: k = 1
            elif f.is_Pow and f.base == ep: k = int(f.exp)
        if k <= order: out += t
    return out


def pmul(a, b, n):
    """truncated product of coefficient lists (index = power), keep powers < n"""
    out = [Fraction(0)] * min(n, len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0 or i >= n: continue
        for j, y in enumerate(b):
            if i + j >= n: break
            out[i + j] += x * y
    return out


def pinv(a, n):
    """1/a as power series, a[0] != 0, n terms"""
    out = [Fraction(0)] * n
    out[0] = 1 / a[0]
    for k in range(1, n):
        s = sum(a[j] * out[k - j] for j in range(1, min(k, len(a) - 1) + 1))
        out[k] = -s / a[0]
    return out


@lru_cache(None)
def gamma1_prod(psums, n):
    """exp(sum_i log Gamma(1 + c_i ep)) given power sums psums[k-1] = sum_i (+-) c_i^k, as sympy series to ep^(n-1)"""
    lg = -gE * psums[0] * ep
    for m in range(2, n):
        lg += (-1)**m * sp.Symbol('z%d' % m) * psums[m - 1] * ep**m / m
    out = sp.Integer(1); term = sp.Integer(1)
    for k in range(1, n):
        term = series_trunc(sp.expand(term * lg / k), n - 1)
        if term == 0: break
        out += term
    return series_trunc(sp.expand(out), n - 1)


def gamma_ratio(num, den, order, egam=0):
    """num, den: lists of (n, a) meaning Gamma(n + a ep).  Laurent series of
    e^{egam ep gE} prod Gamma(num) / prod Gamma(den) through ep^order."""
    P = [Fraction(1)]; Q = [Fraction(1)]
    cs = []
    for sgn, lst in ((1, num), (-1, den)):
        for (n, a) in lst:
            n = int(n); a = Fraction(sp.Rational(a).p, sp.Rational(a).q)
            cs.append((sgn, a))
            # Gamma(n + x) = Gamma(1+x) * prod_{j=1}^{n-1}(j + x)   (n >= 1)
            #             = Gamma(1+x) / prod_{j=n}^{0}(j + x)       (n <= 0)
            if n >= 1:
                fac = [(Fraction(j), a) for j in range(1, n)]; up = True
            else:
                fac = [(Fraction(j), a) for j in range(n, 1)]; up = False
            for (j, aa) in fac:
                lin = [j, aa]
                if (sgn == 1) == up: P = pmul(P, lin, 99)
                else: Q = pmul(Q, lin, 99)
    # strip ep powers
    def val(p):
        for i, x in enumerate(p):
            if x != 0: return i
        return None
    vp, vq = val(P), val(Q)
    if vp is None: return sp.Integer(0)
    shift = vp - vq
    P = P[vp:]; Q = Q[vq:]
    nterm = order - shift + 1
    if nterm <= 0: return sp.Integer(0)
    R = pmul(P, pinv(Q, nterm), nterm)
    # Gamma(1 + a ep) products
    ps = tuple(sum(Fraction(sg) * a**k for sg, a in cs) for k in range(1, nterm + 1))
    E = gamma1_prod(ps, nterm) if nterm > 0 else sp.Integer(1)
    if egam:
        E = series_trunc(sp.expand(E * sp.exp(egam * ep * gE).series(ep, 0, nterm).removeO()), nterm - 1)
    rs = sum(sp.Rational(x.numerator, x.denominator) * ep**(i + shift) for i, x in enumerate(R))
    res = series_trunc(sp.expand(rs * E), order)
    return res


def G(a, b, order=3):
    """one-loop massless G(a,b) incl. e^{ep gE}: a = (n, c) means n + c ep"""
    (na, ca), (nb, cb) = a, b
    return gamma_ratio([(na + nb - 2, ca + cb + 1), (2 - na, -1 - ca), (2 - nb, -1 - cb)],
                       [(na, ca), (nb, cb), (4 - na - nb, -2 - ca - cb)], order, egam=1)


if __name__ == '__main__':
    print('G(1,1)   =', G((1, 0), (1, 0), 2))
    print('ep G11 G(1+ep,1) =', series_trunc(sp.expand(ep * G((1, 0), (1, 0), 4) * G((1, 1), (1, 0), 4)), 2))
    print('ep G11 G(2+ep,1) =', series_trunc(sp.expand(ep * G((1, 0), (1, 0), 4) * G((2, 1), (1, 0), 4)), 2))
