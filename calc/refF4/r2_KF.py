"""Exact small-n expansion of K_F (author eq. in Sec. 3.3, re-derived independently in the report from the
coherent-state algebra:  <F1|Sigma^F|0> = -e^2 (4pi)^(-2-n/2) sqrt(2w) K_F ).
K_F = n I(n),  I = int E_p u (s+t)^-2 (s+tau)^(-n/2) [1 + (3+(n-1)u) tau / (2(s+tau))].
Split I = I_ref + R with I_ref = int E_p (s+t)^(-2-n/2) [1 + (2+n) t/(2(s+t))]  (closed form)
  I_ref = Gamma(-n/2) [B(1+n/2,1+n/2) + (2+n)/2 B(1+n/2,2+n/2)]  (p^2=1)
and R(n) a convergent integral for |n| small.  So K_F(0) = -3 exactly, K_F'(0) = (n I_ref)'(0) + R(0)."""
import numpy as np, mpmath as mp
from common import q2

def nIref(n):
    n = mp.mpf(n)
    return n * mp.gamma(-n / 2) * (mp.beta(1 + n / 2, 1 + n / 2) + (2 + n) / 2 * mp.beta(1 + n / 2, 2 + n / 2))

def R(n, w):
    def f(x, T):
        s, t = x * T, (1 - x) * T
        u = np.exp(-2 * w * t); beta = -np.expm1(-2 * w * t); tau = beta / (2 * w)
        Ep = np.exp(-x * (1 - x) * T)
        full = u * (s + tau)**(-n / 2) * (1 + (3 + (n - 1) * u) * tau / (2 * (s + tau)))
        ref = (s + t)**(-n / 2) * (1 + (2 + n) * t / (2 * (s + t)))
        return Ep / T**2 * (full - ref)
    return q2(f)

print('n*I_ref at n->0:', mp.limit(nIref, 0), '  derivative:', mp.diff(nIref, mp.mpf('1e-30')) if False else mp.diff(lambda z: nIref(z), mp.mpf(0) + mp.mpf('1e-12')))
author = {0.3: [-3.00289, -2.99948, -3.00448, -3.01298], 1: [-2.87450, -2.93449, -3.07136, -3.14894],
          5: [-2.67280, -2.82954, -3.18552, -3.38763]}
d0 = mp.diff(lambda z: nIref(z), mp.mpf('1e-15'))
for w in [0.3, 1, 5]:
    R0 = R(0.0, w)
    print('omega=%3.1f: K_F(0) = -3 exactly; K_F\'(0) = %.6f + %.6f = %.6f' % (w, float(d0), R0, float(d0) + R0))
    vals = []
    for n in [-0.1, -0.05, 0.05, 0.1]:
        vals.append(float(nIref(n)) + n * R(n, w))
    print('    K_F(n) at n=-0.1,-0.05,0.05,0.1:', ' '.join('%.5f' % v for v in vals), '  author:', author[w])
