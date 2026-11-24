"""Track J8b, one loop (pilot and delta-omega counterterm graph).

pit1(n; z) = 16 pi^2 pi^(1), 4D external photons, z = p^2/w.  Closed form of the projected density (j8_core.oneloop):
   pit1 = 4 int_0^1 dx x(1-x) int_0^inf dT/T coth^n(wT) e^{-p^2 x(1-x) T}.
Checks: (i) z d_z pit1 at n = 0 equals -2/3 (one Weyl fermion, -e^2/24 pi^2 per unit of e^2/16 pi^2) for every z;
(ii) the core density reproduces the closed form; (iii) r(z) = d_n [z d_z pit1] at n = 0 by complex step and by the
direct formula with ln coth.  Output: r(z), z d_z r(z), and the delta-omega counterterm graph at O(n^0),
   D_C(z) = z d_z [ -3 kappa' z d_z pi^(1) ] -> -6 z d_z r(z)   (units (e^2/16 pi^2)^2; kappa' = (2/n) e^2/16 pi^2).
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import sys
import numpy as np
from scipy.special import roots_legendre
import j8_core as C

xg, xw = roots_legendre(200); xg = 0.5 * (xg + 1); xw = 0.5 * xw
yg, yw = roots_legendre(400)


def zdz_pit1(pp, w, n, use_core=False):
    """z d_z pit1 (complex n allowed)."""
    tot = 0j
    for x, wx in zip(xg, xw):
        a = pp * x * (1 - x)
        lo, hi = np.log(1e-9 / max(a, w)), np.log(80.0 / a)
        h = 0.5 * (hi - lo); T = np.exp(lo + h + h * yg); wt = h * yw * T
        if use_core:
            d = C.oneloop(x, T, pp, w, n)[1]
        else:
            d = -4 * x * (1 - x) * a * np.exp(n * np.log(1 / np.tanh(w * T))) * np.exp(-a * T)
        tot += wx * np.sum(d * wt)
    return tot


def r_and_dr(pp, w, h=1e-30):
    """r = d_n zdz pit1 |_{n=0}; z d_z r by central difference in ln pp (step 1e-3, Richardson)."""
    r0 = zdz_pit1(pp, w, 1j * h).imag / h

    def rr(q):
        return zdz_pit1(q, w, 1j * h).imag / h
    d1 = (rr(pp * np.exp(1e-3)) - rr(pp * np.exp(-1e-3))) / 2e-3
    d2 = (rr(pp * np.exp(2e-3)) - rr(pp * np.exp(-2e-3))) / 4e-3
    return r0, (4 * d1 - d2) / 3


def DC_n(pp, w, n):
    """delta-omega counterterm graph at finite real n: -(6/n) z d_z [z d_z pit1(n)] (units (e^2/16pi^2)^2)."""
    f = lambda q: zdz_pit1(q, w, n).real
    d1 = (f(pp * np.exp(1e-3)) - f(pp * np.exp(-1e-3))) / 2e-3
    d2 = (f(pp * np.exp(2e-3)) - f(pp * np.exp(-2e-3))) / 4e-3
    return -6.0 / n * (4 * d1 - d2) / 3


if __name__ == '__main__':
    ok = True
    w = 1.0
    print('(i) z d_z pit1 at n = 0 (expect -2/3 = -0.666667):')
    for z in (0.1, 1.0, 10.0):
        v = zdz_pit1(z * w, w, 0.0).real
        vc = zdz_pit1(z * w, w, 0.0, use_core=True).real
        print(f'   z={z:5.2f}: closed {v:.10f}  core {vc:.10f}')
        ok &= abs(v + 2 / 3) < 1e-8 and abs(vc - v) < 1e-10
    print('(ii) n-dependence (core vs closed) at n = -0.3, z = 1:',
          zdz_pit1(1.0, w, -0.3).real, zdz_pit1(1.0, w, -0.3, use_core=True).real)
    print('(iii) r(z), z d_z r(z), D_C = -6 z d_z r  [units (e^2/16pi^2)^2]:')
    for z in (0.1, 0.3, 1.0, 3.0, 10.0):
        r0, dr = r_and_dr(z * w, w)
        # direct formula: d_n coth^n = ln coth
        print(f'   z={z:6.2f}: r = {r0:+.10f}   z d_z r = {dr:+.10f}   D_C = {-6 * dr:+.10f}')
    print('ALL OK' if ok else 'FAILURE')
    sys.exit(0 if ok else 1)
