"""Expand V values: Gamma(1+c eps) = exp(-gamma c eps + sum_{n>=2} zeta_n (-c eps)^n / n), times exp(nloop*gamma*eps)
(MS-bar per loop) and (p_E^2)^(-nloop eps) = exp(-nloop eps L).  Output: dict order -> sympy expr (in z2,z3,z4,z5,L)."""
import sympy as sp
from fractions import Fraction as Fr

z2, z3, z4, z5, L, xi = sp.symbols("z2 z3 z4 z5 L xi")
ZETA = {2: z2, 3: z3, 4: z4, 5: z5}
MAXO = 5


def logser(sig, nloop, order):
    """log of prod Gamma(1+c e)^e * exp(nloop*gamma*e) * exp(-nloop e L), as dict power->coef (powers 1..order)"""
    out = {}
    gsum = sum(c * e for c, e in sig)
    assert gsum == nloop, (sig, nloop)
    out[1] = -nloop * L
    for n in range(2, order + 1):
        s = 0
        for c, e in sig:
            s += e * sp.Rational((-c) ** n, n)
        out[n] = s * ZETA[n]
    return out


def expser(lg, order):
    """exp of series with powers>=1 -> dict power->coef (0..order)"""
    res = {0: sp.Integer(1)}
    term = {0: sp.Integer(1)}
    for k in range(1, order + 1):
        new = {}
        for p1, c1 in term.items():
            for p2, c2 in lg.items():
                if p1 + p2 <= order:
                    new[p1 + p2] = new.get(p1 + p2, 0) + c1 * c2
        term = {p: sp.expand(c / k) for p, c in new.items()}
        for p, c in term.items():
            res[p] = res.get(p, 0) + c
    return res


def expandV(v, nloop, upto=0):
    """v: V or dict sig->series (series coefficients may be Fractions or sympy).  returns dict power->expr for powers <= upto"""
    t = v.t if hasattr(v, "t") else v
    res = {}
    for sig, ser in t.items():
        ser.norm()
        if not ser.c:
            if ser.prec <= upto:
                raise ValueError("precision lost: %d" % ser.prec)
            continue
        lo = ser.v
        if ser.prec <= upto:
            raise ValueError("precision lost: prec %d" % ser.prec)
        order = upto - lo
        ex = expser(logser(sig, nloop, max(order, 1)), max(order, 0)) if order >= 0 else {}
        for i, c in enumerate(ser.c):
            p = ser.v + i
            if p > upto:
                break
            for q, e in ex.items():
                if p + q <= upto:
                    res[p + q] = res.get(p + q, 0) + sp.Rational(c.numerator, c.denominator) * e
    return {k: sp.expand(v) for k, v in res.items()}
