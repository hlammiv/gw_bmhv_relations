"""Integrand (dict (den5, mono9) -> poly(d, eta)) -> value dict eta_power -> V (Gamma-signature -> series)."""
from fractions import Fraction as Fr
from functools import lru_cache
from math import comb
import sympy as sp
import os, pickle
from series import S, lin, NT, dpoly
from integrals import F, F1, V
import wishart

_here = os.path.dirname(os.path.abspath(__file__))
_cache_file = os.path.join(_here, "avg_cache.pkl")
_avg = {}
if os.path.exists(_cache_file):
    with open(_cache_file, "rb") as fh:
        _avg = pickle.load(fh)


def avg_matrix(r):
    if r not in _avg:
        _avg[r] = wishart.avg_matrix(r)
        with open(_cache_file, "wb") as fh:
            pickle.dump(_avg, fh)
    return _avg[r]


eps = sp.Symbol("eps")


@lru_cache(maxsize=None)
def ratN_series(expr_str):
    """rational function of N (as string) at N = d - 1 = 3 - 2 eps -> series"""
    e = sp.sympify(expr_str, locals={"N": wishart.Nsym})
    e = sp.together(e.subs(wishart.Nsym, 3 - 2 * eps))
    num, den = sp.fraction(sp.factor(e))
    def poly_series(p):
        p = sp.Poly(sp.expand(p), eps)
        r = S.zero(NT + 4)
        terms = p.all_coeffs()[::-1]
        c = [Fr(int(sp.numer(x)), int(sp.denom(x))) for x in terms]
        return S(0, c + [Fr(0)] * (NT + 4 - len(c))).norm()
    return poly_series(num) / poly_series(den)


def poly_to_series(poly):
    """poly dict (dpow, epow) -> dict epow -> series"""
    byE = {}
    for (dp, ep), x in poly.items():
        byE.setdefault(ep, {})[dp] = x
    return {ep: dpoly(dd) for ep, dd in byE.items()}


def mono_add(m, i, n=1):
    m = list(m)
    m[i] += n
    return m


def average(acc):
    """BMHV: replace barred KK KL LL by full invariants. acc values poly(d,eta); output values dict epow->series"""
    out = {}
    for (den5, m), poly in acc.items():
        ser = poly_to_series(poly)
        a, b, c = m[6], m[7], m[8]
        base = list(m[:6]) + [0, 0, 0]
        if a == b == c == 0:
            _accum(out, (den5, tuple(base)), ser, Fr(1))
            continue
        # KK = kp^2/pp + B11, KL = kp lp/pp + B12, LL = lp^2/pp + B22
        for a1 in range(a + 1):
            for b1 in range(b + 1):
                for c1 in range(c + 1):
                    pre = comb(a, a1) * comb(b, b1) * comb(c, c1)
                    mm = list(base)
                    # parallel parts
                    mm[3] += 2 * (a - a1) + (b - b1)
                    mm[4] += (b - b1) + 2 * (c - c1)
                    mm[5] -= (a - a1) + (b - b1) + (c - c1)
                    r = a1 + b1 + c1
                    if r == 0:
                        _accum(out, (den5, tuple(mm)), ser, Fr(pre))
                        continue
                    A = avg_matrix(r)[(a1, b1, c1)]
                    for (x, y, z), coefN in A.items():
                        cs = ratN_series(str(coefN))
                        # G11^x G12^y G22^z, G11 = kk - kp^2/pp, G12 = kl - kp lp/pp, G22 = ll - lp^2/pp
                        for x1 in range(x + 1):
                            for y1 in range(y + 1):
                                for z1 in range(z + 1):
                                    p2 = comb(x, x1) * comb(y, y1) * comb(z, z1) * (-1) ** ((x - x1) + (y - y1) + (z - z1))
                                    m2 = list(mm)
                                    m2[0] += x1
                                    m2[1] += y1
                                    m2[2] += z1
                                    m2[3] += 2 * (x - x1) + (y - y1)
                                    m2[4] += (y - y1) + 2 * (z - z1)
                                    m2[5] -= (x - x1) + (y - y1) + (z - z1)
                                    _accum(out, (den5, tuple(m2)), {e: s * cs for e, s in ser.items()}, Fr(pre * p2))
    return out


def _accum(out, key, ser, x):
    d = out.setdefault(key, {})
    for e, s in ser.items():
        t = s.scale(x)
        d[e] = d[e] + t if e in d else t


def to_series(acc):
    return {k: poly_to_series(v) for k, v in acc.items()}


# numerator substitutions: variable -> dict numerator-vector -> coef  (numerator vector lowers indices)
E = [tuple(1 if i == j else 0 for i in range(5)) for j in range(5)]
Z5 = (0, 0, 0, 0, 0)
SUBS = {0: {E[0]: Fr(1)},
        1: {E[0]: Fr(1, 2), E[1]: Fr(1, 2), E[4]: Fr(-1, 2)},
        2: {E[1]: Fr(1)},
        3: {E[0]: Fr(1, 2), Z5: Fr(1, 2), E[2]: Fr(-1, 2)},
        4: {E[1]: Fr(1, 2), Z5: Fr(1, 2), E[3]: Fr(-1, 2)}}


@lru_cache(maxsize=None)
def numer(m5):
    """product of substitutions for exponents m5 (kk kl ll kp lp) -> tuple of (vec, coef)"""
    r = {Z5: Fr(1)}
    for var, n in enumerate(m5):
        for _ in range(n):
            new = {}
            for v1, x in r.items():
                for v2, y in SUBS[var].items():
                    v = tuple(p + q for p, q in zip(v1, v2))
                    new[v] = new.get(v, 0) + x * y
            r = new
    return tuple((v, x) for v, x in r.items() if x != 0)


def integrate(ser_acc, nloop):
    """ser_acc: dict (den5, mono9-with-capitals-zero) -> dict epow -> series.  returns dict epow -> V"""
    res = {}
    for (den5, m), sd in ser_acc.items():
        assert m[6] == m[7] == m[8] == 0
        for vec, x in numer(tuple(m[:5])):
            idx = tuple(a - b for a, b in zip(den5, vec))
            if nloop == 1:
                assert idx[1] == idx[3] == idx[4] == 0, idx
                val = F1(idx[0], idx[2])
            else:
                val = F(idx)
            if not val.t:
                continue
            for e, s in sd.items():
                term = val.scale(s * x)
                res[e] = res[e] + term if e in res else term
    return res
