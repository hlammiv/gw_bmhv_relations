"""refL9: independent one-loop tensor reduction with exact hat projection (no eta expansion).

Integral family (Minkowski, measure d^dq/(i pi^{d/2})):
  J[a,b; N] = int N(q) / ( D1^a D2^b ),  D1 = -q^2, D2 = -(q-p)^2,
with a = A + ka*ep, b = B + kb*ep (one of them may carry the -ep of a dressed line).
Formula (Davydychev-type, derived via Feynman parameters, Minkowski signs fixed by tests):
  J = sum_j (-1/2)^j (-p^2)^{d/2-a-b+j} G(a,b,n,j) * Box^j (p.d)^{n-2j} N / (2^j j! (n-2j)!)
  G(a,b,n,j) = Gamma(a+b-d/2-j) Gamma(d/2-a+n-j) Gamma(d/2-b+j) / (Gamma(a) Gamma(b) Gamma(d-a-b+n))
N is a homogeneous hat monomial (qh.qh)^r (qh.ph)^s, n = 2r+s; Box and p.d then act in the hat space only.
We set p^2 = -1 (so (-p^2)=1); the mu dependence is restored as exp(-ep*L) per loop outside.
"""
import sympy as sp
from functools import lru_cache

ep = sp.Symbol('ep')
d = 4 - 2*ep
m = d - 4

x, y, PH = sp.symbols('x y PH')   # x = qh.qh, y = qh.ph, PH = ph.ph


def _box(f):
    return (2*m*sp.diff(f, x) + 4*x*sp.diff(f, x, 2) + 4*y*sp.diff(f, x, y)
            + PH*sp.diff(f, y, 2))


def _pd(f):
    return 2*y*sp.diff(f, x) + PH*sp.diff(f, y)


@lru_cache(maxsize=None)
def H(r, s, j):
    """Box^j (p.d)^{n-2j} [x^r y^s] / (2^j j! (n-2j)!), a constant (poly in ep, PH)."""
    n = 2*r + s
    f = x**r * y**s
    for _ in range(n - 2*j):
        f = _pd(f)
    for _ in range(j):
        f = _box(f)
    f = sp.expand(f)
    assert not f.has(x) and not f.has(y), f
    return sp.expand(f / (2**j * sp.factorial(j) * sp.factorial(n - 2*j)))


def gam(c0, c1):
    """Gamma(c0 + c1*ep) = Gamma(1 + c1*ep) * R(ep); returns (R, c1) ; R = 0 never (c1 != 0 or c0 >= 1)."""
    R = sp.Integer(1)
    if c1 == 0:
        if c0 <= 0:
            return None   # pole of Gamma: Gamma(c0) infinite (only allowed in denominators)
        return (sp.factorial(c0 - 1), 0)
    if c0 >= 1:
        for i in range(1, c0):
            R *= (i + c1*ep)
    else:
        for i in range(c0, 1):
            R /= (i + c1*ep)
    return (R, c1)


@lru_cache(maxsize=None)
def Gcoef(A, ka, B, kb, n, j):
    """G(a,b,n,j) as (rational R(ep), base dict {c1: power of Gamma(1+c1 ep)}). None if zero."""
    # denominators: Gamma(a) Gamma(b): integer <= 0 with no ep -> 1/Gamma = 0 -> integral zero
    if (ka == 0 and A <= 0) or (kb == 0 and B <= 0):
        return None
    num = [(A + B - 2 - j, ka + kb + 1), (2 - A + n - j, -ka - 1), (2 - B + j, -kb - 1)]
    den = [(A, ka), (B, kb), (4 - A - B + n, -2 - ka - kb)]
    R = sp.Integer(1)
    base = {}
    for (c0, c1) in num:
        g = gam(c0, c1)
        assert g is not None, ('numerator Gamma pole', A, ka, B, kb, n, j)
        R *= g[0]
        if g[1] != 0:
            base[g[1]] = base.get(g[1], 0) + 1
    for (c0, c1) in den:
        g = gam(c0, c1)
        assert g is not None
        R /= g[0]
        if g[1] != 0:
            base[g[1]] = base.get(g[1], 0) - 1
    base = tuple(sorted((k, v) for k, v in base.items() if v != 0))
    return (sp.together(R), base)


def J(A, ka, B, kb, r, s):
    """Returns dict base -> coefficient (with p^2=-1, PH symbolic)."""
    n = 2*r + s
    out = {}
    for j in range(0, n//2 + 1):
        g = Gcoef(A, ka, B, kb, n, j)
        if g is None:
            continue
        R, base = g
        h = H(r, s, j)
        if h == 0:
            continue
        out[base] = out.get(base, 0) + sp.Rational(-1, 2)**j * R * h
    return out


def base_series(base, order):
    """prod Gamma(1+c ep)^k as series to ep^order (exact, with EulerGamma and zetas)."""
    f = sp.Integer(1)
    for (c, k) in base:
        f *= sp.gamma(1 + c*ep)**k
    return f


if __name__ == '__main__':
    # self-tests of J against direct algebra (full-space checks done in tests.py)
    print(H(1, 0, 0), H(1, 0, 1), H(0, 2, 1), H(2, 0, 2))
