"""Independent check of the kite F(1,1,1,1,1) through O(e) with e^{e gamma} per loop."""
from mpmath import mp, gamma, euler, exp, zeta, pi, mpf
mp.dps = 50


def G(a, b, e):
    d = 4 - 2*e
    return gamma(d/2-a)*gamma(d/2-b)*gamma(a+b-d/2)/(gamma(a)*gamma(b)*gamma(d-a-b))*exp(e*euler)


def F(e):
    d = 4 - 2*e
    return 2*(G(2, 1, e)*G(1, 1, e) - G(1, 1, e)*G(2, 1+e, e))/(d-4)


h = mpf(10)**-12
f0 = (F(h) + F(-h))/2
f1 = (F(h) - F(-h))/(2*h)
print("F0", f0, " 6z3", 6*zeta(3))
print("F1", f1, " 9z4", 9*pi**4/90, " 9z4+12z3", pi**4/10+12*zeta(3))
from mpmath import diff, taylor
mp.dps = 60
c = taylor(F, mpf(10)**-30, 2)
print("taylor", c[0], c[1])
print("F1-12z3-9z4", c[1]-12*zeta(3)-9*pi**4/90)
