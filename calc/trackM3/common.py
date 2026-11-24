"""
Track M3 common helpers.
* tl0: calc/trackM2/twoloop.py loaded with u = khat^2/k^2 set to 0 (external k four-dimensional),
  source otherwise unchanged (the module text is executed with the single line `U = FLD(u)`
  replaced by `U = FLD(0)`).
* value dicts (engine format) -> numerical Laurent series in e (mpmath), with the master
  M = F(1,1,1,1;1+e) (key kite.MKEY) inserted from its numerical Taylor series.
"""
import os
import sys
import types
HERE = os.path.dirname(os.path.abspath(__file__))
M2 = os.path.join(HERE, "..", "trackM2")
for p in (HERE, M2):
    if p not in sys.path:
        sys.path.insert(0, p)
import mpmath as mp
import sympy as sp
from engine import FLD, e, u, vadd, vscale, vmul


def load_twoloop_u0():
    src = open(os.path.join(M2, "twoloop.py")).read()
    assert src.count("U = FLD(u)") == 1
    src = src.replace("U = FLD(u)", "U = FLD(0)")
    mod = types.ModuleType("twoloop_u0")
    mod.__file__ = os.path.join(M2, "twoloop.py")
    exec(compile(src, "twoloop_u0", "exec"), mod.__dict__)
    return mod


def at_u0(val):
    us = sp.Symbol('u')
    out = {}
    for k, r in val.items():
        x = sp.sympify(r.as_expr()).subs(us, 0)
        if x != 0:
            out[k] = FLD.from_expr(sp.together(x))
    return out


# ------------------------------------------------------------------ numerical series
class Ser:
    """truncated Laurent series sum_{n=lo}^{hi} c_n e^n with mpf coefficients."""
    def __init__(self, coeffs, lo, hi):
        self.c = dict(coeffs)
        self.lo, self.hi = lo, hi

    def __add__(self, o):
        lo, hi = min(self.lo, o.lo), min(self.hi, o.hi)
        c = {n: self.c.get(n, 0) + o.c.get(n, 0) for n in range(lo, hi + 1)}
        return Ser(c, lo, hi)

    def __mul__(self, o):
        if not isinstance(o, Ser):
            return Ser({n: v*o for n, v in self.c.items()}, self.lo, self.hi)
        lo = self.lo + o.lo
        hi = min(self.hi + o.lo, o.hi + self.lo)
        c = {}
        for i, a in self.c.items():
            for j, b in o.c.items():
                if lo <= i + j <= hi:
                    c[i + j] = c.get(i + j, 0) + a*b
        return Ser(c, lo, hi)

    __rmul__ = __mul__

    def coef(self, n):
        assert self.lo <= n <= self.hi, (n, self.lo, self.hi)
        return self.c.get(n, mp.mpf(0))


_gcache = {}


def gamma_ser(c, p, hi):
    """(Gamma(1+c e) e^{gamma c e})^p as series to e^hi."""
    k = (c, p, hi)
    if k in _gcache:
        return _gcache[k]
    # log = sum_{n>=2} zeta(n) (-c e)^n / n
    lg = {n: p*mp.zeta(n)*(-c)**n/n for n in range(2, hi + 1)}
    # exp of series
    res = {0: mp.mpf(1)}
    term = {0: mp.mpf(1)}
    for m in range(1, hi//2 + 1):
        new = {}
        for i, a in term.items():
            for j, b in lg.items():
                if i + j <= hi:
                    new[i + j] = new.get(i + j, 0) + a*b
        term = {k2: v/m for k2, v in new.items()}
        for k2, v in term.items():
            res[k2] = res.get(k2, 0) + v
    s = Ser(res, 0, hi)
    _gcache[k] = s
    return s


def rat_ser(r, lo_guess, hi):
    """exact Laurent expansion of a rational function of e (FLD element, u-free)."""
    es = sp.Symbol('e')
    ex = sp.together(sp.sympify(r.as_expr()))
    num, den = sp.fraction(ex)
    dp = sp.Poly(den, es)
    low = min(m[0] for m in dp.monoms())
    den2 = sp.expand(den/es**low)
    ser = sp.series(num/den2, es, 0, hi + low + 1).removeO()
    pol = sp.Poly(sp.expand(ser), es)
    c = {}
    for (n,), v in pol.terms():
        if n - low <= hi:
            c[n - low] = mp.mpf(sp.Rational(v).p)/mp.mpf(sp.Rational(v).q)
    return Ser(c, -low, hi)


def val_ser(val, hi, Mser=None):
    tot = None
    for key, r in val.items():
        rs = rat_ser(r, 0, hi + 8)
        g = Ser({0: mp.mpf(1)}, 0, hi + 8)
        for c, p in key:
            if c == 1000:
                for _ in range(p):
                    g = g*Mser
            else:
                g = g*gamma_ser(c, p, hi + 8)
        t = rs*g
        t = Ser({n: v for n, v in t.c.items() if n <= hi}, t.lo, min(t.hi, hi))
        tot = t if tot is None else tot + t
    return tot


def master_series(order=7, dps=40):
    import master
    with mp.workdps(dps + 10):
        c = master.taylor_coeffs(lambda z: master.kite_msbar(z, 1 + z), order,
                                 r=mp.mpf('0.1'), N=112)
    return Ser({n: x.real for n, x in enumerate(c)}, 0, order)


def identify(x, names=("1", "z3", "z5", "pi4", "z3^2", "pi6"), tol=None):
    basis = {"1": mp.mpf(1), "z3": mp.zeta(3), "z5": mp.zeta(5), "pi2": mp.pi**2,
             "pi4": mp.pi**4, "z3^2": mp.zeta(3)**2, "pi6": mp.pi**6, "pi2z3": mp.pi**2*mp.zeta(3)}
    vec = [x] + [basis[n] for n in names]
    rel = mp.pslq(vec, maxcoeff=10**12, maxsteps=10**6, tol=tol)
    if rel is None or rel[0] == 0:
        return None
    return " + ".join("(%s)*%s" % (sp.Rational(-rel[i + 1], rel[0]), n)
                      for i, n in enumerate(names) if rel[i + 1] != 0) or "0"


def vdump(val):
    """value dict -> picklable {key: str}"""
    return {k: str(r.as_expr()) for k, r in val.items()}


def vload(d):
    return {k: FLD.from_expr(sp.sympify(s)) for k, s in d.items()}
