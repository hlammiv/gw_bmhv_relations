#!/usr/bin/env python3
"""Track J4b, k2: the mu^2 p^2 (power) term of the fixed-mode amplitude: one-loop counterterm defects.
Complements k1 [6] (two-loop hard region at O(p^2)).  Shows that the 4D outer integral of the p^2 term is
log divergent at fixed mu (delta pole), i.e. G(mu) is not finite pointwise in its pure-power part."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from pj_lib import eps, dl, xi, t, kk, kp, pp, h, outer, taylor_den, tcoeff
def fixed(num, a, b, order):
    tot = 0
    for poly, bb in taylor_den(1, 2*kp, pp, b, order):
        e = tcoeff(sp.expand(num.subs({pp: t**2*pp, kp: t*kp}, simultaneous=True))*poly, order)
        if e != 0: tot += outer(e, a + bb, 0)*(-1)**(a + bb)
    return tot
cs, cf = -xi/eps, (5 + xi)/6
for order, lab in [(2, 'p^2 mu^2'), (4, 'p^4')]:
    base = [fixed(h*4*pp, 1, 1, order), fixed(h*h*4*pp, 1, 2, order), fixed(h*h*4*pp, 2, 1, order)]
    s_ = -sp.Rational(1, 2)*cs*(-base[0] + base[1] + base[2])/pp**(order//2)
    f_ = -sp.Rational(1, 2)*cf*(-3*base[0] + base[1] + base[2])/pp**(order//2)
    for nm, e in [('c_s part', s_), ('c_f part', f_)]:
        e = sp.together(e)
        res = sp.factor(sp.limit(dl*e, dl, 0))
        print('%-9s %-7s delta-pole residue = %s ; finite = %s' % (lab, nm, res, sp.factor(sp.limit(e - res/dl, dl, 0))))
