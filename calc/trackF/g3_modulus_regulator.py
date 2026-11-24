"""G3: check of the referee's results for the 4D-gauge-field version (derivation/trackF/referee_report.md, Part 2;
referee code calc/refFF/r3_tower_sums.py).  Independent implementation.

 1. Pauli-Villars conditions as Abel sums: S0 = sum g_k q^k = ((1+q)/(1-q))^n -> 0 for n<0;
    S1 = sum k g_k q^k -> 0 only for n<-1, = -1/2 at n=-1, divergent for -1<n<0.  At n=-1: g_k = 2(-1)^k.
    (level sums done explicitly from the polynomial weights g_k(n) = sum_{a+b=k} C(n+a-1,a) C(n,b).)
 2. transverse photon two-point function: -6 J(n) - 1/n -> gamma_E + ln(p^2/w) - 5/3,
    J = int_0^1 dx x(1-x) int_0^inf dt/t exp(-t x(1-x) p^2) coth^n(w t);  remainder O(n), non-polynomial in p^2/w.
"""
import sys
import numpy as np
from scipy.integrate import quad

def gk_list(n, kmax):
    # coefficients of ((1+q)/(1-q))^n by the recurrence from (1-q^2) Z' = 2 n Z:  (k+1) g_{k+1} = 2 n g_k + (k-1) g_{k-1}
    g = [1.0, 2.0 * n]
    for k in range(1, kmax):
        g.append((2 * n * g[k] + (k - 1) * g[k - 1]) / (k + 1))
    return np.array(g)

ok = True
print("1. Abel sums from explicit weights (kmax = 4e5)")
for n in (-0.5, -1.0, -1.5, -2.0):
    g = gk_list(n, 400000); k = np.arange(len(g))
    row = []
    for eps in (1e-2, 1e-3):
        q = 1 - eps; row.append((np.sum(g * q**k), np.sum(k * g * q**k)))
    print(f"   n={n:+.1f}: (S0,S1) at 1-q=1e-2: ({row[0][0]:+.3e},{row[0][1]:+.3e});  1e-3: ({row[1][0]:+.3e},{row[1][1]:+.3e})")
    if n == -1.0:
        good = np.allclose(g[1:6], [-2, 2, -2, 2, -2]) and abs(row[1][1] + 0.5) < 1e-3; ok &= good
        print("        n=-1: g_k = 2(-1)^k and S1 -> -1/2:", 'OK' if good else 'FAIL')
    if n < -1: ok &= abs(row[1][1]) < abs(row[0][1])
    ok &= abs(row[1][0]) < abs(row[0][0])
print("   recurrence check g_3(n) = (4n^3+2n)/3 at n=0.7:", abs(gk_list(0.7, 5)[3] - (4 * 0.7**3 + 2 * 0.7) / 3) < 1e-14)

print("\n2. transverse part:  -6J - 1/n  vs  gamma_E + ln(p^2/w) - 5/3")
def I(n, M2, w=1.0):
    f = lambda t: np.exp(-t * M2) * np.tanh(w * t)**(-n) / t
    return sum(quad(f, a, b, epsabs=0, epsrel=1e-12, limit=400)[0] for a, b in ((0, 1e-4), (1e-4, 1e-1), (1e-1, 5), (5, np.inf)))
for p2 in (0.3, 1.0, 5.0):
    vals = []
    for n in (-0.02, -0.01):
        J = quad(lambda x: x * (1 - x) * I(n, x * (1 - x) * p2), 0, 1, epsrel=1e-10, limit=200)[0]
        vals.append(-6 * J - 1 / n)
    ext = 2 * vals[1] - vals[0]; target = np.euler_gamma + np.log(p2) - 5 / 3
    good = abs(ext - target) < 2e-3; ok &= good
    print(f"   p^2/w={p2}: n=-0.02: {vals[0]:+.5f}  n=-0.01: {vals[1]:+.5f}  extrapolated {ext:+.5f}  target {target:+.5f};  O(n) slope {(vals[1]-vals[0])/0.01:+.3f}  {'OK' if good else 'FAIL'}")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
