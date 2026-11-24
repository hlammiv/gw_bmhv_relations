"""Referee M3: Feynman-parameter (quasi-Monte-Carlo) value of F(1,1,1,1,a), independent of Kotikov.
U = (x1+x3+x5)(x2+x4+x5) - x5^2,  F = U (x3+x4) - [x3^2 (x2+x4+x5) + 2 x3 x4 x5 + x4^2 (x1+x3+x5)]  (-k^2 = 1)."""
import numpy as np
from scipy.stats import qmc
from scipy.special import gamma
import math, sys

def val(eps, a, m=22, seed=1):
    d = 4 - 2*eps
    s = qmc.Sobol(4, scramble=True, seed=seed)
    tot = 0.0; n = 0
    for _ in range(8):
        u = s.random(2**(m - 3))
        # smooth the endpoint singularities: u -> u^2(3-2u)
        w = 6*u*(1 - u); u = u*u*(3 - 2*u)
        u1, u2, u3, u4 = u.T
        x1 = u1; r = 1 - u1
        x2 = r*u2; r = r*(1 - u2)
        x3 = r*u3; r = r*(1 - u3)
        x4 = r*u4; x5 = r*(1 - u4)
        J = (1 - u1)**3*(1 - u2)**2*(1 - u3)*w.prod(axis=1)
        U = (x1 + x3 + x5)*(x2 + x4 + x5) - x5**2
        Fp = U*(x3 + x4) - (x3**2*(x2 + x4 + x5) + 2*x3*x4*x5 + x4**2*(x1 + x3 + x5))
        A = 4 + a
        f = J*x5**(a - 1)*U**(A - 1.5*d)/Fp**(A - d)
        tot += f.sum(); n += len(f)
    return gamma(A - d)/gamma(a)*math.exp(2*eps*np.euler_gamma)*tot/n

if __name__ == "__main__":
    print("eps=0, a=1:", [val(0.0, 1.0, seed=s) for s in (1, 2)], " 6 zeta3 = 7.2123414")
    for e in (0.1, -0.1):
        print("eps=%g a=1+eps:" % e, [val(e, 1 + e, seed=s) for s in (1, 2)])
