"""SC3 item (4), revision after referee SC3: the tower sum sum_k g_k c_k(Lambda) is only CONDITIONALLY convergent.
(i)  g_k from coth^n x = sum_k g_k e^{-2kx}: alternating tail 2^{-n} (-1)^k k^{|n|-1}/Gamma(-n) on top of the
     k^{n-1} tail; sum |g_k| diverges for -1 < n <= 0 (it grows like K^{|n|}), while the partial sums S_K -> 0.
(ii) Leading (in p/Lambda) local term of a level of mass m under a spherical cutoff Lambda: surface flux
     V_mu(m) = 2 Lambda^3 <n_mu tr[a/ S a/ S a/ S]>_{|l|=Lambda},  S = 1/(i l/ + m).  Claim (by hand):
     V(m) = V(0) (1 + 3 mu^2)/(1 + mu^2)^3,  mu = m/Lambda,  V(0) = -2 i a^2 a_mu.  Checked here with the 24-cell
     (a spherical 5-design on S^3; the integrand n_mu x cubic is degree 4).  So c(mu) = -(1/6) f(mu^2),
     f(x) = (1+3x)/(1+x)^3, monotone decreasing from 1 to 0 (f' = -6x/(1+x)^4): total variation 1, Lambda-independent.
(iii) Summation by parts: sum_k g_k f(2k/Lambda^2) = sum_k S_k [f_k - f_{k+1}] -> 0 as Lambda -> infinity.
"""
import itertools
from math import gamma
import numpy as np

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
GAM = np.array([np.block([[Z2, -1j * s_], [1j * s_, Z2]]) for s_ in (sx, sy, sz)] + [np.block([[Z2, I2], [I2, Z2]])])
sl = lambda v: np.tensordot(v, GAM, axes=1)

# 24-cell vertices: permutations of (+-1, +-1, 0, 0)/sqrt 2  (spherical 5-design on S^3)
C24 = set()
for i, j in itertools.combinations(range(4), 2):
    for si in (1, -1):
        for sj in (1, -1):
            v = [0.0] * 4; v[i] = si; v[j] = sj; C24.add(tuple(v))
C24 = np.array(sorted(C24)) / np.sqrt(2.0)
assert len(C24) == 24
assert abs((C24[:, 0]**4).mean() - 3 / 24) < 1e-14 and abs((C24[:, 0]**2 * C24[:, 1]**2).mean() - 1 / 24) < 1e-14

a = np.array([0.3, -0.5, 0.2, 0.7]); a2 = a @ a
print("(ii) surface flux V_mu(m)/(a^2 a_mu) at Lambda = 1 (24-cell average) vs -2i (1+3mu^2)/(1+mu^2)^3")
for mu in (0.0, 0.3, 1.0, 2.5):
    V = np.zeros(4, complex)
    for n in C24:
        S = np.linalg.inv(1j * sl(n) + mu * np.eye(4)); X = sl(a) @ S
        V += 2 * n * np.trace(X @ X @ X) / len(C24)
    print("   mu = %.1f : %s   closed form %+.12f i" % (mu, np.round(V / (a2 * a), 12), -2 * (1 + 3 * mu**2) / (1 + mu**2)**3))


def gk(n, K):
    b1 = [1.0]; b2 = [1.0]
    for j in range(1, K + 1):
        b1.append(b1[-1] * (n - j + 1) / j)
        b2.append(b2[-1] * (n + j - 1) / j)
    return np.convolve(b1, b2)[:K + 1]


K = 400000
for n in (-0.5, -0.1):
    g = gk(n, K); S = np.cumsum(g)
    print("\n(i) n = %.1f" % n)
    for k in (100, 101, 10000, 10001):
        print("   g_%d = %+.6e   alternating asymptote 2^-n (-1)^k k^(|n|-1)/Gamma(-n) = %+.6e"
              % (k, g[k], 2**(-n) * (-1)**k * k**(abs(n) - 1) / gamma(-n)))
    for KK in (4000, 40000, 400000):
        print("   K = %6d : sum_{k<=K} |g_k| = %10.3f   S_K = %+.3e   S_{K-1} = %+.3e" % (KK, np.abs(g[:KK + 1]).sum(), S[KK], S[KK - 1]))
    print("(iii) sum_k g_k f(2k/Lambda^2), f(x) = (1+3x)/(1+x)^3 (tail beyond K negligible: f ~ 3 Lambda^4/(4 k^2))")
    for L in (1.0, 3.0, 10.0, 30.0, 100.0):
        x = 2.0 * np.arange(K + 1) / L**2
        print("   Lambda = %6.1f : %+.6e" % (L, (g * (1 + 3 * x) / (1 + x)**3).sum()))
