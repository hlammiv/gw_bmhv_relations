"""refSC2 r1b: int_0^oo u du S(u), S(u) = sum_{k>=1} g_k F_k(u) by explicit level sum (no proper time, no swap).
g_k from coth^n(wt) = (1+q)^n (1-q)^-n; F_k = -m^4/(u+m^2)^4, m^2 = 2k (w=1).  Tail u > U from S ~ c u^(n-2)."""
import numpy as np
from math import gamma
def binser(a, K):
    c = np.empty(K); c[0] = 1.0
    for j in range(1, K): c[j] = c[j-1] * (a - j + 1) / j
    return c
for n in (-0.5, -0.3, -1.5):
    K = 2_000_000
    g = np.convolve(binser(n, K), binser(-n, K) * (-1.0)**np.arange(K))[:K] if K <= 20000 else None
    # convolution of length 2e6 is too slow directly; use FFT
    A = binser(n, K); B = binser(-n, K) * (-1.0)**np.arange(K)
    L = 1 << (2*K - 1).bit_length()
    g = np.fft.irfft(np.fft.rfft(A, L) * np.fft.rfft(B, L), L)[:K]
    m2 = 2.0 * np.arange(1, K); gk = g[1:]
    x, wx = np.polynomial.legendre.leggauss(40)
    edges = np.linspace(np.log(1e-6), np.log(1e4), 60)
    tot = 0.0
    for a_, b_ in zip(edges[:-1], edges[1:]):
        Lg = 0.5*(b_-a_)*x + 0.5*(b_+a_); W = 0.5*(b_-a_)*wx
        for Lu, wu in zip(Lg, W):
            u = np.exp(Lu)
            S = np.sum(gk * (-(m2/(u+m2))**2 / (u+m2)**2))
            tot += wu * u * u * S
    c = gamma(2 - n) * (-n * (1 + n) / 6); U = 1e4
    tail = -c * U**n / n
    print(f"n={n}: int u du S(u) = {tot+tail:.8f}  (body {tot:.8f}, tail {tail:.2e}); referee analytic 1/6 = {1/6:.8f}; SC2 claim 0")
