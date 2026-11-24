import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mpmath as mp
mp.mp.dps = 30
from master import kite_msbar
from kite import F2, F2x, MKEY
from engine import FLD
import sympy as sp

def ev(val, eps, M=None):
    """numeric value of an engine value dict at e = eps (gamma_E dropped convention)."""
    tot = mp.mpf(0)
    es = sp.Symbol('e')
    for key, r in val.items():
        x = sp.sympify(r.as_expr()).subs(es, sp.Rational(str(eps)) if not isinstance(eps, mp.mpc) else 0)
        num = mp.mpf(sp.N(r.as_expr().subs(es, sp.nsimplify(str(eps))), 40)) if True else None
        g = mp.mpf(1)
        for c, p in key:
            if c == 1000:
                g *= M**p
            else:
                g *= (mp.gamma(1 + c*eps)*mp.exp(mp.euler*c*eps))**p
        tot += num*g
    return tot

eps = mp.mpf('0.13')
for a in (1, 2, 3):
    k = kite_msbar(eps, a); f = ev(F2(1, 1, 1, 1, a), eps)
    print("a=%d  Kotikov*e^{2 e gamma} = %s   engine F2 = %s   ratio %s" % (a, mp.nstr(k, 20), mp.nstr(f, 20), mp.nstr(k/f, 20)))
M = kite_msbar(eps, 1 + eps)
for n5 in (2, 3):
    t = ev(F2x(1, 1, 1, 1, n5, 1), eps, M)
    k = kite_msbar(eps, n5 + eps)
    print("rung %d+e: tower from M = %s   Kotikov = %s" % (n5, mp.nstr(t, 20), mp.nstr(k, 20)))
from master import taylor_coeffs
mp.mp.dps = 40
t0 = time.time()
c = taylor_coeffs(lambda z: kite_msbar(z, 1 + z), 6, r=mp.mpf('0.1'), N=96)
print("M(e) = F(1,1,1,1;1+e) Taylor coefficients (%.0fs):" % (time.time() - t0))
for n, x in enumerate(c):
    print(" ", n, mp.nstr(x.real, 32), " imag %.1e" % float(abs(x.imag)))
print("6 zeta3 =", mp.nstr(6*mp.zeta(3), 32))
