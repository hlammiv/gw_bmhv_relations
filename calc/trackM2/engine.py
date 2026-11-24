"""
Track M2 engine (python/sympy only).

Exact (in eps) evaluation of massless one- and two-loop propagator-type integrals
with BMHV numerators and a d-dimensional external momentum k, plus the outer
one-loop integration over k that turns the two-loop three-photon function at
(k,-k,0) into the three-loop fermion-photon vertex at zero photon momentum.

Conventions: d = 4-2e, Minkowski, D_q = -q^2, measure [dl] = d^dl/(i pi^{d/2}),
MSbar (one factor e^{gamma e} per loop is implied; gamma_E is dropped from the
Gamma expansions, which is legitimate because every loop carries exactly one
unit of 'Gamma weight', see check in gkey_weight).

G(a,b) = int [dl] D_l^-a D_{l-k}^-b  (Q=-k^2=1)
       = Gamma(d/2-a)Gamma(d/2-b)Gamma(a+b-d/2)/(Gamma(a)Gamma(b)Gamma(d-a-b)).
Values are stored as {key: R(e,u)} with key a sorted tuple ((c,power),...)
meaning prod Gamma(1+c e)^power, and R a rational function.
"""
from functools import lru_cache
from itertools import permutations
from math import factorial, comb
from sympy.polys.fields import field
from sympy.polys.rings import ring
from sympy import QQ

FLD, e, u = field("e,u", QQ)
DOM = FLD.to_domain()
ONE = FLD.one
ZERO = FLD.zero
Dm1 = 3 - 2*e          # d-1


# ---------------------------------------------------------------- Gamma keys
def _kmul(k1, k2):
    d = dict(k1)
    for c, p in k2:
        d[c] = d.get(c, 0) + p
    return tuple(sorted((c, p) for c, p in d.items() if p != 0))


def vadd(v1, v2, f=1):
    out = dict(v1)
    for k, r in v2.items():
        out[k] = out.get(k, ZERO) + f*r
    return {k: r for k, r in out.items() if r != 0}


def vscale(v, f):
    if f == 0:
        return {}
    return {k: r*f for k, r in v.items()}


def vmul(v1, v2):
    out = {}
    for k1, r1 in v1.items():
        for k2, r2 in v2.items():
            k = _kmul(k1, k2)
            out[k] = out.get(k, ZERO) + r1*r2
    return {k: r for k, r in out.items() if r != 0}


def _gam(m0, m1):
    """Gamma(m0 + m1 e) = R(e) * Gamma(1+m1 e)^(1 if m1 else 0). None if pole."""
    if m1 == 0:
        if m0 >= 1:
            return ONE*factorial(m0 - 1), ()
        return None
    r = ONE
    if m0 >= 1:
        for i in range(1, m0):
            r *= (i + m1*e)
    else:
        for i in range(m0, 1):
            r /= (i + m1*e)
    return r, ((m1, 1),)


@lru_cache(maxsize=None)
def G(a0, a1, b0, b1):
    """one-loop G(a0+a1 e, b0+b1 e) as a value dict."""
    den = [_gam(a0, a1), _gam(b0, b1), _gam(4 - a0 - b0, -2 - a1 - b1)]
    if any(x is None for x in den):
        return {}
    num = [_gam(2 - a0, -1 - a1), _gam(2 - b0, -1 - b1), _gam(a0 + b0 - 2, a1 + b1 + 1)]
    if any(x is None for x in num):
        raise ZeroDivisionError("pole in G(%s,%s,%s,%s)" % (a0, a1, b0, b1))
    r = ONE
    key = ()
    for x, k in num:
        r *= x
        key = _kmul(key, k)
    for x, k in den:
        r /= x
        key = _kmul(key, tuple((c, -p) for c, p in k))
    return {key: r}


def cavg(m):
    """<cos^m> in D=d-1 dimensions: (m-1)!!/(D(D+2)...(D+m-2)), 0 for odd m."""
    if m % 2:
        return ZERO
    r = ONE
    for i in range(m//2):
        r *= FLD(2*i + 1)/(Dm1 + 2*i)
    return r


# ---------------------------------------------------------------- two-loop F
RA, A1, A2, A3, A4 = ring("D1,D2,D3,D4", DOM)
RB, B3, B5, Brho, BR, BRi = ring("D3,D5,rho,R,Ri", DOM)
RC, C2, C4 = ring("D2,D4", DOM)
half = FLD(1)/2


@lru_cache(maxsize=None)
def _polyA(n):
    """D5^n for a5=-n<=0, averaged over the relative orientation of t1,t2."""
    x1 = (A1 + 1 - A3)*half
    x2 = (A2 + 1 - A4)*half
    t11 = -A1 + x1**2
    t22 = -A2 + x2**2
    base = A1 + A2 - 2*x1*x2
    tot = RA.zero
    for m in range(0, n + 1, 2):
        tot += comb(n, m)*base**(n - m)*(2**m)*cavg(m)*(t11*t22)**(m//2)
    return tot


@lru_cache(maxsize=None)
def _polyB(n):
    """D1^n (a1=-n<=0) in terms of D3,D5 (l1 loop), rho=r.k, R=D4."""
    y = (B3 + BR - B5)*half*BRi
    s2 = -B3 + y**2*BR
    kp2 = -1 + Brho**2*BRi
    base = B3 + 1 - 2*y*Brho
    tot = RB.zero
    for m in range(0, n + 1, 2):
        tot += comb(n, m)*base**(n - m)*(2**m)*cavg(m)*(s2*kp2)**(m//2)
    return tot


@lru_cache(maxsize=None)
def _rhopow(p):
    return ((1 - C2 + C4)*half)**p


@lru_cache(maxsize=None)
def F2(a1, a2, a3, a4, a5):
    """two-loop massless propagator integral, Q=1:
       D1=-l1^2, D2=-l2^2, D3=-(l1-k)^2, D4=-(l2-k)^2, D5=-(l1-l2)^2."""
    if a5 <= 0:
        out = {}
        for (i1, i2, i3, i4), c in _polyA(-a5).terms():
            g1 = G(a1 - i1, 0, a3 - i3, 0)
            if not g1:
                continue
            g2 = G(a2 - i2, 0, a4 - i4, 0)
            if not g2:
                continue
            out = vadd(out, vscale(vmul(g1, g2), c))
        return out
    if a1 > 0 and a2 > 0 and a3 > 0 and a4 > 0:
        pref = 1/(4 - 2*e - a1 - a3 - 2*a5)
        out = {}
        out = vadd(out, F2(a1 + 1, a2, a3, a4, a5 - 1), a1*pref)
        out = vadd(out, F2(a1 + 1, a2 - 1, a3, a4, a5), -a1*pref)
        out = vadd(out, F2(a1, a2, a3 + 1, a4, a5 - 1), a3*pref)
        out = vadd(out, F2(a1, a2, a3 + 1, a4 - 1, a5), -a3*pref)
        return out
    if a1 > 0:
        if a2 <= 0:
            return F2(a2, a1, a4, a3, a5)
        if a3 <= 0:
            return F2(a3, a4, a1, a2, a5)
        return F2(a4, a3, a2, a1, a5)
    # a1 <= 0, a5 > 0
    out = {}
    for (i3, i5, ir, iR, iRi), c in _polyB(-a1).terms():
        b3, b5 = a3 - i3, a5 - i5
        g1 = G(b3, 0, b5, 0)
        if not g1:
            continue
        # l1 integral gives R^(2 - e - b3 - b5) * R^(iR - iRi)
        a4n = a4 - (2 - b3 - b5) - (iR - iRi)
        for (j2, j4), c2 in _rhopow(ir).terms():
            g2 = G(a2 - j2, 0, a4n - j4, 1)
            if not g2:
                continue
            out = vadd(out, vscale(vmul(g1, g2), c*c2))
    return out


# ---------------------------------------------------------------- series
def series_of(val, order, var=None):
    """Laurent expansion in e of a value dict; gamma_E dropped (MSbar).
       Returns sympy expression, with zeta symbols z2,z3,z4,z5 and u."""
    import sympy as sp
    es, us = sp.symbols("e u")
    z = {2: sp.pi**2/6, 3: sp.zeta(3), 4: sp.pi**4/90, 5: sp.zeta(5), 6: sp.pi**6/945,
         7: sp.zeta(7)}
    tot = 0
    for key, r in val.items():
        lg = 0
        for c, p in key:
            lg += p*sum(z[n]*(-c*es)**n/n for n in range(2, 8))
        rr = sp.sympify(r.as_expr()).subs({sp.Symbol("e"): es, sp.Symbol("u"): us})
        rr = sp.together(rr)
        num, den = sp.fraction(rr)
        # leading power of e in den
        dpoly = sp.Poly(den, es)
        low = min(m[0] for m in dpoly.monoms())
        ex = sp.series(sp.exp(lg), es, 0, order + low + 1).removeO()
        full = sp.series(num*ex/sp.expand(den/es**low), es, 0, order + low + 1).removeO()
        tot += sp.expand(full/es**low)
    tot = sp.expand(tot)
    return sum(sp.factor(tot.coeff(es, n))*es**n for n in range(-8, order + 1))


def gkey_weight(key):
    """sum c*power: equals minus the number of loops for a consistent key."""
    return sum(c*p for c, p in key)
