"""refSC2 r1: referee check of the SC2 C2 claim "level-summed integrand integrates to exactly zero, no cutoff".

Per-level angular-averaged (a^2)^2 integrand (per Dirac, measure d^4l/pi^2 = u du, u = l^2):
    F(u,m) = -m^4/(u+m^2)^4,  F(u,0) = 0 for u > 0,  int u du F = -1/6 for every m > 0.
(F is taken from SC2 and refFF agreement: per-level -1/6; not in dispute.)
Tower: Dirac levels m_k^2 = 2 w k with weights g_k from coth^n(w t) = sum_k g_k e^{-2wkt} (g_0 = 1 = zero mode).

A. Pointwise level sum S(u) = sum_{k>=1} g_k F_k(u) (the k=0 term is identically zero for u > 0),
   computed (i) by explicit level sum, (ii) by proper time with weight coth^n - 1.
B. I = int_0^oo u du S(u) with no cutoff (absolutely convergent for n < 0).  Analytic claim: I = +1/6 for every n<0
   (i.e. -(1/6) * Abel-sum_{k>=1} g_k = -(1/6)(0 - 1)), NOT 0.
C. Gaussian-cutoff law for the full tower incl. zero-mode surface value: -(pi n (1-n^2)/(6 sin pi n)) (L^2/w)^n per Dirac.
"""
import numpy as np
from scipy import integrate
from math import gamma, pi, sin
w = 1.0

def binser(a, K):
    c = np.empty(K); c[0] = 1.0
    for j in range(1, K): c[j] = c[j-1] * (a - j + 1) / j
    return c
def gk(n, K):
    # coth^n(wt) = (1+q)^n (1-q)^(-n), q = e^{-2wt}
    A = binser(n, K); B = binser(-n, K) * (-1.0)**np.arange(K)
    return np.convolve(A, B)[:K]

def S_proper(u, n):
    f = lambda t: (np.cosh(w*t)/np.sinh(w*t))**n - 1 if t < 30 else 0.0
    g = lambda t: f(t) * np.exp(-t*u) * (-t + u*t**2 - u**2*t**3/6)
    v = 0
    for a, b in [(0, 1/(1+u)), (1/(1+u), 10/(1+u)), (10/(1+u), 60/(1+u) + 30)]:
        v += integrate.quad(g, a, b, limit=400, epsabs=0, epsrel=1e-12)[0]
    return v

def S_levels(u, n, K=200000):
    g = gk(n, K); k = np.arange(1, K); m2 = 2*w*k
    return np.sum(g[1:] * (-m2**2 / (u + m2)**4))

for n in (-0.5, -0.3):
    print(f"n={n}: S(u) proper-time vs explicit level sum (K=2e5):")
    for u in (0.1, 1.0, 10.0):
        print("   u=%5.1f  %.10f  %.10f" % (u, S_proper(u, n), S_levels(u, n)))
    print("   Abel sum_{k>=1} g_k check: sum g_k e^{-2k*1e-4} =", np.sum(gk(n,200000)[1:]*np.exp(-2e-4*np.arange(1,200000))), "(-> -1)")

for n in (-0.5, -0.3, -1.5):
    c = gamma(2 - n) * w**(-n) * (-n * (1 + n) / 6)
    U = 1e5
    body = integrate.quad(lambda L: np.exp(2*L) * S_proper(np.exp(L), n), np.log(1e-8), np.log(U), limit=400, epsrel=1e-10)[0]
    tail = -c * U**n / n
    print(f"n={n}: int u du S(u) = {body+tail:.8f} (body {body:.8f}, tail {tail:.2e});  SC2 claim 0;  referee analytic +1/6 = 0.16666667")

for n in (-0.5,):
    law = -pi*n*(1-n**2)/(6*sin(pi*n))
    print(f"n={n}: Gaussian-cutoff coefficient of (L^2/w)^n: per Dirac {law:.8f}, per Weyl-eq {law/2:.8f};"
          f" SC2 tex formula -pi n(n^2-1)/(12 sin pi n) = {-pi*n*(n**2-1)/(12*sin(pi*n)):.8f}; SC2 .out (no minus) = {pi*n*(n**2-1)/(12*sin(pi*n)):.8f}")
