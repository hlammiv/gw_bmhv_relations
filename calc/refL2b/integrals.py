"""Massless one- and two-loop propagator integrals, Euclidean, measure d^dk/pi^(d/2) per loop, p^2 = 1.

Independent route (not the Schwinger/dimension-shift engine of calc/trackL2):
  * one loop: closed Feynman-parameter formula for  int (k.u)^j / [(k^2)^a ((k-q)^2)^b]  (a, b may be n + c*eps);
  * two loops, family D1=k^2, D2=l^2, D3=(k-p)^2, D4=(l-p)^2, D5=(k-l)^2, any integer indices:
    triangle-rule IBP on (D1,D3,D5) until a line is gone, then nested / factorised one-loop formulas.
Results are dicts  sig -> Series  where sig encodes a product of Gamma(1+c*eps)^e, kept unexpanded.
"""
from fractions import Fraction as Fr
from math import comb, factorial
from functools import lru_cache
from series import S, lin, NT
import sys

sys.setrecursionlimit(100000)


class Zero(Exception):
    pass


@lru_cache(maxsize=None)
def _linprod(lo, hi, c, prec):
    """prod_{k=lo}^{hi} (k + c eps) as series"""
    r = S.const(1, prec)
    for k in range(lo, hi + 1):
        r = r * lin(k, c, prec)
    return r


def gamma_factor(n, c, e, prec=NT):
    """Gamma(n + c eps)^e  ->  (series, {c: e}) ; raises Zero for 1/Gamma(nonpositive integer)."""
    if c == 0:
        if n >= 1:
            return S.const(Fr(factorial(n - 1)) ** e, prec), {}
        if e < 0:
            raise Zero
        raise ValueError("Gamma(%d) in numerator" % n)
    if n >= 1:
        r = _linprod(1, n - 1, c, prec)
    else:
        r = _linprod(n, 0, c, prec).inv()
    if e == 1:
        return r, {c: 1}
    if e == -1:
        return r.inv(), {c: -1}
    raise ValueError


def sigkey(d):
    return tuple(sorted((k, v) for k, v in d.items() if v != 0))


class V:
    """value = sum_sig series * prod Gamma(1+c eps)^e"""
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = t if t is not None else {}

    def __add__(self, o):
        t = dict(self.t)
        for k, s in o.t.items():
            t[k] = t[k] + s if k in t else s
        return V(t)

    def scale(self, x):
        if isinstance(x, S):
            return V({k: s * x for k, s in self.t.items()})
        x = Fr(x)
        if x == 0:
            return V()
        return V({k: s.scale(x) for k, s in self.t.items()})

    def __mul__(self, o):
        t = {}
        for k1, s1 in self.t.items():
            d1 = dict(k1)
            for k2, s2 in o.t.items():
                d = dict(d1)
                for c, e in k2:
                    d[c] = d.get(c, 0) + e
                k = sigkey(d)
                pr = s1 * s2
                t[k] = t[k] + pr if k in t else pr
        return V(t)


def gprod(args):
    """args: list of (n, c, e). Returns V or zero V."""
    ser = S.const(1)
    sig = {}
    try:
        for n, c, e in args:
            s, d = gamma_factor(n, c, e)
            ser = ser * s
            for k, v in d.items():
                sig[k] = sig.get(k, 0) + v
    except Zero:
        return V()
    return V({sigkey(sig): ser})


def poch_half(s):
    r = Fr(1)
    for i in range(s):
        r *= Fr(1, 2) + i
    return r


def J(a, b, j):
    """int d^dk/pi^(d/2) (k.u)^j / [(k^2)^a ((k-q)^2)^b] = sum_s  out[s] * (u^2)^s (q.u)^(j-2s) (q^2)^(d/2+s-a-b)
    a, b = (n, c) meaning n + c eps.  Returns dict s -> V."""
    out = {}
    an, ac = a
    bn, bc = b
    for s in range(j // 2 + 1):
        pre = comb(j, 2 * s) * poch_half(s)
        g = gprod([(an + bn - s - 2, ac + bc + 1, 1),
                   (j - s + 2 - an, -1 - ac, 1),
                   (2 + s - bn, -1 - bc, 1),
                   (an, ac, -1), (bn, bc, -1),
                   (4 + j - an - bn, -2 - ac - bc, -1)])
        if g.t:
            out[s] = g.scale(pre)
    return out


def Jscalar(a, b, j):
    """same with u = q = p, p^2 = 1"""
    r = V()
    for s, v in J(a, b, j).items():
        r = r + v
    return r


def multinom(n):
    for i in range(n + 1):
        for j in range(n + 1 - i):
            m = n - i - j
            yield i, j, m, factorial(n) // (factorial(i) * factorial(j) * factorial(m))


def canon(a):
    a1, a2, a3, a4, a5 = a
    cands = [(a1, a2, a3, a4, a5), (a3, a4, a1, a2, a5), (a2, a1, a4, a3, a5), (a4, a3, a2, a1, a5)]
    return max(cands)


_memo = {}


def F(a):
    a = tuple(a)
    key = canon(a)
    if key in _memo:
        return _memo[key]
    r = _F(a)
    _memo[key] = r
    return r


def _F(a):
    a1, a2, a3, a4, a5 = a
    # scaleless: a vertex where only one line attaches
    if a5 <= 0:
        return base5(a)
    if a2 <= 0:
        return base2(a)
    if a4 <= 0:
        return base2((a3, a4, a1, a2, a5))
    if a1 <= 0:
        return base2((a2, a1, a4, a3, a5))
    if a3 <= 0:
        return base2((a4, a3, a2, a1, a5))
    # triangle rule
    c = lin(4 - 2 * a5 - a1 - a3, -2)
    r = V()
    r = r + F((a1 + 1, a2, a3, a4, a5 - 1)).scale(a1)
    r = r + F((a1 + 1, a2 - 1, a3, a4, a5)).scale(-a1)
    r = r + F((a1, a2, a3 + 1, a4, a5 - 1)).scale(a3)
    r = r + F((a1, a2, a3 + 1, a4 - 1, a5)).scale(-a3)
    return r.scale(c.inv())


def base5(a):
    a1, a2, a3, a4, a5 = a
    n = -a5
    r = V()
    for i, j, m, mult in multinom(n):
        pre = mult * (-2) ** m
        Jk = J((a1 - i, 0), (a3, 0), m)
        for s, vk in Jk.items():
            vl = Jscalar((a2 - j - s, 0), (a4, 0), m - 2 * s)
            if vl.t:
                r = r + (vk * vl).scale(pre)
    return r


def base2(a):
    a1, a2, a3, a4, a5 = a
    n = -a2
    r = V()
    for i, m, rr, mult in multinom(n):
        pre = mult * 2 ** m
        Jl = J((a4 - i, 0), (a5, 0), m)
        for s, vl in Jl.items():
            t = m - 2 * s
            beta = (a3 - 2 - s + a4 - i + a5, 1)
            acc = V()
            for r2 in range(t + 1):
                vk = Jscalar((a1, 0), beta, r2)
                if vk.t:
                    acc = acc + vk.scale(comb(t, r2) * (-1) ** (t - r2))
            if acc.t:
                r = r + (vl * acc).scale(pre)
    return r


def F1(a1, a3):
    """one-loop int 1/[(k^2)^a1 ((k-p)^2)^a3], p^2=1"""
    return Jscalar((a1, 0), (a3, 0), 0)
