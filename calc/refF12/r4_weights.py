"""r4: analytic/statistical pieces of (c3) and (d1), independent numerics.
(c3) w_1(a,b;n) from a direct Monte Carlo-free route: at n = 3 (absolutely convergent after a UV-safe Schwinger cut is
     NOT available), so instead: (i) the Schwinger-mixture formula re-derived by direct 2D quadrature over (alpha_1,
     alpha_2) at n = 0.5, 1; (ii) its n -> 0 limit vs the closed form; (iii) n = 1 closed form sqrt(a)/(sqrt a + sqrt b).
(d1) n = 1 skew regulator: closed form rho_1 - p_K(0) E|eta| ln a, from direct 2D quadrature with the excluded strips."""
import numpy as np
from scipy.integrate import quad, dblquad
from scipy.stats import norm


def w1_alpha(a, b, n):
    """int da1 da2 (a1 a2)^{-n/2} e^{-a1 a - a2 b} a2/(a1+a2) / (same without ratio); polar-like via a1 = s v."""
    f = lambda s, v, num: s * (s * s * v * (1 - v))**(-n / 2) * np.exp(-s * (a * v + b * (1 - v))) * ((1 - v) if num else 1)
    nu = dblquad(lambda s, v: f(s, v, True), 0, 1, 0, np.inf, epsabs=1e-13, epsrel=1e-11)[0]
    de = dblquad(lambda s, v: f(s, v, False), 0, 1, 0, np.inf, epsabs=1e-13, epsrel=1e-11)[0]
    return nu / de


def w1_n0(a, b):
    return 0.5 if a == b else a * b * (np.log(b / a) - (b - a) / b) / (b - a)**2


def w1_n0_direct(a, b):
    nu = quad(lambda v: (1 - v) / (a * v + b * (1 - v))**2, 0, 1, epsabs=1e-14)[0]
    de = quad(lambda v: 1 / (a * v + b * (1 - v))**2, 0, 1, epsabs=1e-14)[0]
    return nu / de


print('(c3) b/a   n->0 closed   n->0 direct    n=1 alpha-quad   n=1 sqrt-form   n=0.5 alpha-quad')
for (a, b) in ((1.0, 1.0), (1.0, 3.0), (1.0, 10.0), (1.0, 25.0)):
    print(f'  {b / a:5.1f}  {w1_n0(a, b):.8f}  {w1_n0_direct(a, b):.8f}  {w1_alpha(a, b, 1.0):.8f}  '
          f'{np.sqrt(a) / (np.sqrt(a) + np.sqrt(b)):.8f}  {w1_alpha(a, b, 0.5):.8f}')

# (d1): two legs, sigma = (1, 0.6); K = kh1 + kh2, eta = kh1 - rho1 K.  Skew exclusion as in the worker's note.
s1, s2 = 1.0, 0.6
rho = s1**2 / (s1**2 + s2**2)
sK = np.sqrt(s1**2 + s2**2); se = np.sqrt(s1**2 * s2**2 / (s1**2 + s2**2))
pK0 = norm.pdf(0, scale=sK); Eeta = se * np.sqrt(2 / np.pi)
aa = 3.0
pred = rho - pK0 * Eeta * np.log(aa)
print(f'\n(d1) rho_1 = {rho:.6f}; skew prediction rho_1 - p_K(0) E|eta| ln a = {pred:.6f}')
for dl in (1e-2, 1e-3, 1e-4):
    # E[w1 ; allowed] where w1 = rho + eta/K; normalization by P(allowed)
    def inner(eta):
        lo, hi = (-dl, aa * dl) if eta > 0 else (-aa * dl, dl)
        g = lambda K: norm.pdf(K, scale=sK) * (rho + eta / K)
        v = quad(g, -12, lo, limit=400, epsabs=1e-13)[0] + quad(g, hi, 12, limit=400, epsabs=1e-13)[0]
        p = norm.cdf(lo, scale=sK) + 1 - norm.cdf(hi, scale=sK)
        return norm.pdf(eta, scale=se) * v, norm.pdf(eta, scale=se) * p
    num = quad(lambda e: inner(e)[0], -8 * se, 0, limit=200)[0] + quad(lambda e: inner(e)[0], 0, 8 * se, limit=200)[0]
    den = quad(lambda e: inner(e)[1], -8 * se, 0, limit=200)[0] + quad(lambda e: inner(e)[1], 0, 8 * se, limit=200)[0]
    print(f'  delta = {dl:.0e}: E[w1] = {num / den:.6f}')
for dl in (1e-2, 1e-3):
    # even regulator: E[kh1 K/(K^2 + delta^2)] = rho E[K^2/(K^2+delta^2)]
    v = quad(lambda K: norm.pdf(K, scale=sK) * rho * K * K / (K * K + dl * dl), -12, 12, points=[0], limit=400)[0]
    print(f'  even regulator delta = {dl:.0e}: {v:.6f}')
