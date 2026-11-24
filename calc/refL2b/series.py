"""Truncated Laurent series in eps with exact rational coefficients and precision tracking.

S(v, c): sum_i c[i] eps^(v+i), known up to (excluding) eps^prec, prec = v + len(c).
"""
from fractions import Fraction as Fr

NT = 9          # number of terms kept for leaf quantities


class S:
    __slots__ = ("v", "c")

    def __init__(self, v, c):
        self.v = v
        self.c = list(c)

    @property
    def prec(self):
        return self.v + len(self.c)

    @staticmethod
    def const(x, prec=None):
        if prec is None:
            prec = NT
        x = Fr(x)
        if x == 0:
            return S(prec, [])
        return S(0, [x] + [Fr(0)] * (prec - 1))

    @staticmethod
    def zero(prec):
        return S(prec, [])

    def norm(self):
        i = 0
        while i < len(self.c) and self.c[i] == 0:
            i += 1
        if i:
            self.v += i
            self.c = self.c[i:]
        return self

    def coef(self, n):
        i = n - self.v
        if n >= self.prec:
            raise ValueError("coefficient eps^%d beyond precision %d" % (n, self.prec))
        if i < 0:
            return Fr(0)
        return self.c[i]

    def __add__(self, o):
        if not isinstance(o, S):
            o = S.const(o, self.prec if self.prec > 0 else NT)
        p = min(self.prec, o.prec)
        v = min(self.v, o.v)
        if v >= p:
            return S(p, [])
        c = [Fr(0)] * (p - v)
        for i, x in enumerate(self.c):
            j = self.v + i - v
            if j < p - v:
                c[j] += x
        for i, x in enumerate(o.c):
            j = o.v + i - v
            if j < p - v:
                c[j] += x
        return S(v, c).norm()

    __radd__ = __add__

    def __neg__(self):
        return S(self.v, [-x for x in self.c])

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def scale(self, x):
        x = Fr(x)
        if x == 0:
            return S(self.prec, [])
        return S(self.v, [x * y for y in self.c])

    def __mul__(self, o):
        if not isinstance(o, S):
            return self.scale(o)
        if not self.c or not o.c:
            p = min(self.v + o.prec, o.v + self.prec)
            return S(p, [])
        v = self.v + o.v
        p = min(self.v + o.prec, o.v + self.prec)
        n = p - v
        c = [Fr(0)] * max(n, 0)
        a, b = self.c, o.c
        for i in range(min(len(a), n)):
            ai = a[i]
            if ai == 0:
                continue
            for j in range(min(len(b), n - i)):
                c[i + j] += ai * b[j]
        return S(v, c).norm()

    __rmul__ = __mul__

    def inv(self):
        self.norm()
        if not self.c:
            raise ZeroDivisionError("series inverse of zero")
        a = self.c
        n = len(a)
        b = [Fr(0)] * n
        b[0] = 1 / a[0]
        for k in range(1, n):
            s = Fr(0)
            for j in range(1, k + 1):
                s += a[j] * b[k - j]
            b[k] = -s * b[0]
        return S(-self.v, b)

    def __truediv__(self, o):
        if not isinstance(o, S):
            return self.scale(1 / Fr(o))
        return self * o.inv()

    def __repr__(self):
        terms = []
        for i, x in enumerate(self.c):
            if x != 0:
                terms.append("%s*e^%d" % (x, self.v + i))
        return "S[" + " + ".join(terms) + " + O(e^%d)]" % self.prec


def lin(a, b, prec=None):
    """series of a + b*eps"""
    if prec is None:
        prec = NT
    a, b = Fr(a), Fr(b)
    if a == 0 and b == 0:
        return S(prec, [])
    c = [a, b] + [Fr(0)] * max(prec - 2, 0)
    return S(0, c[:max(prec, 2)]).norm()


EPS = lin(0, 1)
D = lin(4, -2)          # d = 4 - 2 eps


def dpoly(coeffs, prec=None):
    """polynomial in d given as {power: Fraction} -> series"""
    if prec is None:
        prec = NT
    res = S(prec, [])
    for k, x in coeffs.items():
        t = S.const(x, prec)
        for _ in range(k):
            t = t * lin(4, -2, prec)
        res = res + t
    return res
