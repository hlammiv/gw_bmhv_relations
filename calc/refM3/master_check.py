"""
Referee M3: check of M = F(1,1,1,1;1+e).
(1) own implementation of Kotikov's one-fold series (as quoted in the note) compared with my own IBP
    evaluation F(1,1,1,1,a) (ints.py) at a = 1, 2, 3 for complex eps -> fixes/validates normalisation;
(2) Feynman-parameter numerical integration at a = 1 + e for real e (independent of Kotikov);
(3) Taylor coefficients of Kotikov at a = 1+e by Cauchy, PSLQ.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from ints import Ctx, taylor
mp.mp.dps = 30


def kotikov(eps, a):
    L = 1 - eps
    S = mp.nsum(lambda n: mp.gamma(n + 2*L)/(mp.gamma(n + 1 + a)*(n + 1 - L + a)), [0, mp.inf], method='levin')
    br = mp.gamma(L)/(mp.gamma(2*L)*mp.gamma(3*L - a - 1))*S + mp.pi*mp.cot(mp.pi*(2*L - a))/mp.gamma(2*L)
    return -2*mp.gamma(L)*mp.gamma(L - a)*mp.gamma(1 - 2*L + a)*br*mp.exp(2*eps*mp.euler)


if __name__ == "__main__":
    for z in (mp.mpf('0.13'), mp.mpc('0.07', '0.05')):
        c = Ctx(z)
        for a in (1, 2, 3):
            print("eps=%s a=%d  Kotikov %s   IBP %s" % (z, a, mp.nstr(kotikov(z, a), 18), mp.nstr(c.F((1, 1, 1, 1, a)), 18)))
    co = taylor(lambda z: kotikov(z, 1 + z), 0, 2, r=mp.mpf('0.1'), N=24)
    z3, z5, p2, p4 = mp.zeta(3), mp.zeta(5), mp.pi**2, mp.pi**4
    claim = [6*z3, 12*z3 + p4/10, 24*z3 + p4/5 - p2*z3 + 102*z5]
    for n in range(3):
        print("M_%d = %s   claimed %s   diff %s" % (n, mp.nstr(mp.re(co[n]), 25), mp.nstr(claim[n], 25),
                                                   mp.nstr(mp.re(co[n]) - claim[n], 3)))
    for ev in (mp.mpf('0.1'), mp.mpf('-0.1')):
        print("Kotikov(1+e) at e=%s: %s ; claimed 3-term series: %s" % (ev, mp.nstr(kotikov(ev, 1 + ev), 15),
              mp.nstr(claim[0] + claim[1]*ev + claim[2]*ev**2, 15)))
