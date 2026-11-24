"""
Referee engine (refM2): own Gamma-key algebra, own one-loop G, own Laurent expansion.
Two-loop scalar integrals are taken from the author's calc/trackM2/engine.F2 ONLY after
an independent IBP test (ibp_check.py: all six IBP identities + symmetries).

Value = dict {key: R}, key = tuple sorted ((c, p), ...) meaning prod Gamma(1 + c e)^p,
R in QQ(e, u).  Measure [dl] = e^{e gamma_E} d^dl/(i pi^{d/2}) per loop, d = 4 - 2e.
"""
import sys, os
from math import factorial
import sympy as sp
from sympy.polys.fields import field
from sympy import QQ

FLD, e, u = field("e,u", QQ)
ONE, ZERO = FLD.one, FLD.zero


def kmul(k1, k2):
    d = dict(k1)
    for c, p in k2:
        d[c] = d.get(c, 0) + p
    return tuple(sorted((c, p) for c, p in d.items() if p != 0))


def vadd(a, b, f=ONE):
    out = dict(a)
    for k, r in b.items():
        out[k] = out.get(k, ZERO) + f*r
    return {k: r for k, r in out.items() if r != 0}


def vscale(a, f):
    return {k: r*f for k, r in a.items() if r*f != 0}


def vmul(a, b):
    out = {}
    for k1, r1 in a.items():
        for k2, r2 in b.items():
            k = kmul(k1, k2)
            out[k] = out.get(k, ZERO) + r1*r2
    return {k: r for k, r in out.items() if r != 0}


def gamma_of(n0, c):
    """Gamma(n0 + c e) as (R, key); None for a pole (c == 0, n0 <= 0)."""
    if c == 0:
        if n0 <= 0:
            return None
        return ONE*factorial(n0 - 1), ()
    r = ONE
    if n0 >= 1:
        for i in range(1, n0):
            r = r*(i + c*e)
    else:
        for i in range(n0, 1):
            r = r/(i + c*e)
    return r, ((c, 1),)


def G1(a0, a1, b0, b1):
    """int [dl] D_l^-(a0+a1 e) D_{l-p}^-(b0+b1 e), -p^2 = 1.
    = Gamma(2-e-a)Gamma(2-e-b)Gamma(a+b-2+e)/(Gamma(a)Gamma(b)Gamma(4-2e-a-b))."""
    den = [gamma_of(a0, a1), gamma_of(b0, b1), gamma_of(4 - a0 - b0, -2 - a1 - b1)]
    if any(x is None for x in den):
        return {}
    num = [gamma_of(2 - a0, -1 - a1), gamma_of(2 - b0, -1 - b1), gamma_of(a0 + b0 - 2, 1 + a1 + b1)]
    if any(x is None for x in num):
        raise ZeroDivisionError((a0, a1, b0, b1))
    r, key = ONE, ()
    for x, k in num:
        r = r*x
        key = kmul(key, k)
    for x, k in den:
        r = r/x
        key = kmul(key, tuple((c, -p) for c, p in k))
    return {key: r}


# ------------------------------------------------------------------ series
ES, US = sp.symbols("e u")
Z = {n: sp.zeta(n) for n in range(2, 30)}


def _ser_mul(a, b, n):
    out = [0]*n
    for i in range(n):
        if a[i] == 0:
            continue
        for j in range(n - i):
            out[i + j] += a[i]*b[j]
    return out


def _ser_exp(c, n):
    """exp(sum_{k>=1} c[k] e^k) truncated to n terms (c[0] must be 0)."""
    out = [sp.Integer(1)] + [0]*(n - 1)
    term = [sp.Integer(1)] + [0]*(n - 1)
    for m in range(1, n):
        term = _ser_mul(term, c, n)
        term = [sp.expand(sp.Rational(1, m)*t) for t in term]
        out = [sp.expand(out[i] + term[i]) for i in range(n)]
    return out


def series(val, order, nloops):
    """Laurent series of a value to e^order, MSbar (e^{e gamma} per loop).
    Returns dict {power: sympy expr in u, zeta's}."""
    res = {}
    for key, r in val.items():
        gam = sum(c*p for c, p in key) - nloops
        assert gam == 0, ("gamma_E does not cancel", key, nloops)
        nterm = order + 12
        lg = [0]*nterm
        for c, p in key:
            for k in range(2, nterm):
                lg[k] += p*Z[k]*(-c)**k/sp.Integer(k)
        ex = _ser_exp(lg, nterm)
        num = sp.Poly(sp.sympify(r.numer.as_expr()), ES)
        den = sp.Poly(sp.sympify(r.denom.as_expr()), ES)
        # den = e^low * (d0 + d1 e + ...), d0 != 0
        dc = [sp.sympify(x) for x in den.all_coeffs()[::-1]]
        low = next(i for i, x in enumerate(dc) if x != 0)
        dc = dc[low:]
        nc = [sp.sympify(x) for x in num.all_coeffs()[::-1]]
        need = order + low + 1
        if need <= 0:
            continue
        # inverse of den series
        inv = [0]*need
        inv[0] = sp.Integer(1)/dc[0]
        for m in range(1, need):
            s = 0
            for j in range(1, min(m, len(dc) - 1) + 1):
                s += dc[j]*inv[m - j]
            inv[m] = sp.expand(-s/dc[0])
        ncs = [nc[i] if i < len(nc) else 0 for i in range(need)]
        t = _ser_mul(_ser_mul(ncs, inv, need), ex[:need] + [0]*max(0, need - len(ex)), need)
        for i in range(need):
            pw = i - low
            if t[i] != 0:
                res[pw] = sp.expand(res.get(pw, 0) + t[i])
    return {k: sp.simplify(v) for k, v in res.items() if sp.simplify(v) != 0}


def ser_expr(val, order, nloops):
    s = series(val, order, nloops)
    return sp.expand(sum(v*ES**k for k, v in s.items()))


# ------------------------------------------------------------------ author's F2 (checked by ibp_check.py)
_AUTH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "trackM2")
sys.path.insert(0, _AUTH)
import engine as _auth_engine   # noqa: E402
sys.path.pop(0)


def F2(a1, a2, a3, a4, a5):
    """two-loop massless propagator integral, -k^2 = 1:
    D1=-l1^2, D2=-l2^2, D3=-(l1-k)^2, D4=-(l2-k)^2, D5=-(l1-l2)^2 (author's engine)."""
    v = _auth_engine.F2(a1, a2, a3, a4, a5)
    out = {}
    for k, r in v.items():
        rr = FLD.from_expr(r.as_expr()) if r.field != FLD else r
        out[k] = rr
    return out
