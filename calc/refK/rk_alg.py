"""Referee engine for Track K.  Explicit Euclidean gamma matrices in D0 = 4 + n0 dimensions (Kronecker
products), gamma5 = g0 g1 g2 g3 (HV), all gammas hermitian with square 1.  Nothing is imported from
calc/trackK or calc/trackD.  Polynomials in n = d - 4 are obtained by evaluating at several even D0 and
interpolating exactly (fractions), always with at least one point held out as a check."""
import itertools
from fractions import Fraction as Fr
import numpy as np
import sympy as sp

nS = sp.Symbol('n')
_sx = np.array([[0, 1], [1, 0]], complex); _sy = np.array([[0, -1j], [1j, 0]]); _sz = np.diag([1, -1]).astype(complex)

class Alg:
    def __init__(self, D0):
        assert D0 % 2 == 0 and D0 >= 4
        m = D0 // 2; self.D0 = D0; self.n0 = D0 - 4; self.dim = 2 ** m
        g = []
        for j in range(m):
            for s in (_sx, _sy):
                mats = [_sz] * j + [s] + [np.eye(2)] * (m - j - 1)
                M = mats[0]
                for x in mats[1:]: M = np.kron(M, x)
                g.append(M)
        self.g = g; self.one = np.eye(self.dim, dtype=complex)
        self.g5 = g[0] @ g[1] @ g[2] @ g[3]
        self.PL = (self.one - self.g5) / 2; self.PR = (self.one + self.g5) / 2
        for a in range(D0):
            for b in range(D0):
                assert np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * (a == b) * self.one)
        for a in range(4): assert np.allclose(self.g5 @ g[a], -g[a] @ self.g5)
        for a in range(4, D0): assert np.allclose(self.g5 @ g[a], g[a] @ self.g5)
    def prod(self, idx):
        M = self.one
        for i in idx: M = M @ self.g[i]
        return M
    def tr(self, M): return np.trace(M) / self.dim     # normalised trace, tr 1 = 1

def rat(x, maxden=10**6):
    x = complex(x); assert abs(x.imag) < 1e-8, x
    f = Fr(x.real).limit_denominator(maxden); assert abs(float(f) - x.real) < 1e-8, x
    return f

def interp(points, maxdeg=None):
    """points: {n0: Fraction}; exact polynomial in nS through all but the last point, last point checked."""
    ns = sorted(points)
    use = ns[:-1]
    poly = sp.interpolate([(sp.Integer(k), sp.Rational(points[k].numerator, points[k].denominator)) for k in use], nS)
    chk = poly.subs(nS, ns[-1]); p = points[ns[-1]]
    assert chk == sp.Rational(p.numerator, p.denominator), ("interpolation check failed", points, poly)
    if maxdeg is not None: assert sp.degree(poly, nS) <= maxdeg if poly != 0 else True
    return sp.expand(poly)
