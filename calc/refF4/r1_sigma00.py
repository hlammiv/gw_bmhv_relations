"""Independent check of Sigma_00 (theory B), derived in the report from the level decomposition:
A = int s/(s+t)^3 (s+tau)^(-n/2) E_p (2+n u) + (1-xi) int s^2 p^2/(s+t)^3 (s+tau)^(-n/2) E_p.
(1) exact-in-n DR: A_F^DR + A_xi^DR(xi=0) = 0 identically (Landau gauge zero), A^DR = xi A_F^DR.
(2) exact slopes D'(0) as n-derivative integrals (no extrapolation), compared to the author's table."""
import numpy as np, mpmath as mp
from common import q2

def AFDR(n): return (2 + n) * mp.gamma(-n / 2) * mp.beta(2 + n / 2, 1 + n / 2)
def AxDR(n): return mp.gamma(1 - n / 2) * mp.beta(2 + n / 2, n / 2)
for n in [-0.7, -0.3, 0.2, 0.9, 1.5]:
    print('n=%5.2f  A_F^DR + A_xi^DR(xi=0) = %.3e   A_F^DR = %.10f' % (n, AFDR(n) + AxDR(n), AFDR(n)))
s = mp.mpf('1e-6'); ser = AFDR(s)
print('A_F^DR(n=1e-6) + 2/n + gamma_E - 1 =', AFDR(s) + 2 / s + mp.euler - 1, ' (should be O(n))')

def slopes(w):
    def fF(x, T):
        s, t = x * T, (1 - x) * T
        u = np.exp(-2 * w * t); beta = -np.expm1(-2 * w * t); tau = beta / (2 * w)
        Ep = np.exp(-x * (1 - x) * T)
        return s / T**3 * Ep * (np.log1p((t - tau) / (s + tau)) - beta)
    def fx(x, T):
        s, t = x * T, (1 - x) * T
        beta = -np.expm1(-2 * w * t); tau = beta / (2 * w)
        Ep = np.exp(-x * (1 - x) * T)
        return 0.5 * s**2 / T**3 * Ep * np.log1p((t - tau) / (s + tau))
    return q2(fF), q2(fx)
author = {0.3: (-0.252, 0.0903), 1: (-0.498, 0.1688), 5: (-0.907, 0.2586)}
for w in [0.3, 1, 5]:
    a, b = slopes(w)
    print('omega=%4.1f  D_F\'(0)=%.6f (author %.4f)   D_xi\'(0)=%.6f (author %.4f)' % (w, a, author[w][0], b, author[w][1]))
