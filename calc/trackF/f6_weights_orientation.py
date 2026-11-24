"""F6: weights as functions of n, orientation, and the 'evanescent tower' statement.

 1. Anti-hedgehog W -> -W at integer n (brute force): the zero mode sits in the top form, index = (-1)^n.
    (-1)^n has no continuation that keeps the opposite chirality at n -> 0.
 2. Harmonic hedgehog: level multiplicities g_k(n) (Taylor coefficients of coth^n) are polynomials in n,
    g_0 = 1 and g_k(0) = 0 for k >= 1, g_k = 2n/k (k odd) + O(n^2).  Checked against the brute-force
    multiplicities at n=1..4 by Lagrange interpolation (not against the generating function itself).
 3. Tower as a DR-like regulator of the chirality-even part: for n<0
        I(n) = int_0^inf dt/t exp(-t Q^2) coth(w t)^n      (zero mode + tower, log-divergent mode by mode)
    converges, and I(n) + 1/n has a finite limit as n -> 0-:  the O(n) tower turns the logarithmic divergence
    of the zero-mode loop into a 1/n pole.  The chirality-odd combination Z_R - Z_L = 1 has no n dependence.
"""
import sys
import numpy as np, scipy.sparse as sp, sympy
from scipy.integrate import quad
from tf_common import Bosons, fermions, low_spectrum

def form_T(n, K, w, b=1.0):
    B = Bosons(n, K + 1, b); psi, NF = fermions(n)
    D = sum(sp.kron(B.d[a], sp.csr_matrix(psi[a].T - psi[a])) + sp.kron(w * B.x[a], sp.csr_matrix(psi[a].T + psi[a])) for a in range(n))
    bos_ok = B.N <= K; par = NF % 2
    return D.tocsr(), np.where(np.kron(bos_ok, par == 0))[0], np.where(np.kron(bos_ok, par == 1))[0]

ok = True
print("1. anti-hedgehog (w=-1): zero modes in R (even forms) and L (odd forms)")
mult = {}
for n, K in [(1, 8), (2, 7), (3, 6), (4, 5)]:
    D, cR, cL = form_T(n, K, -1.0)
    eR = low_spectrum(D, cR, 300); eL = low_spectrum(D, cL, 300)
    zR, zL = int(np.sum(eR < 1e-9)), int(np.sum(eL < 1e-9))
    good = (zR - zL) == (-1)**n and zR + zL == 1; ok &= good
    print(f"   n={n}: #zero R={zR}, L={zL}, index={zR-zL}  expected (-1)^n={(-1)**n}  {'OK' if good else 'FAIL'}")
    D, cR, cL = form_T(n, K, +1.0)
    e = np.concatenate([low_spectrum(D, cR, 300), low_spectrum(D, cL, 300)])
    mult[n] = [int(np.sum(np.abs(e - 2 * k) < 1e-8)) for k in range(5)]

print("\n2. multiplicities g_k(n): interpolation of brute-force n=1..4 data vs Taylor coefficients of coth^n")
ns, q = sympy.symbols('n q')
ser = sympy.series(sympy.exp(ns * sympy.log((1 + q) / (1 - q))), q, 0, 5).removeO()
for k in range(0, 4):
    gk = sympy.expand(sympy.Poly(ser, q).coeff_monomial(q**k))
    # degree-k polynomial through (0, ?), fixed by the k+1 brute-force points n=1..k+1 (k<=3)
    pts = [(m, mult[m][k]) for m in range(1, k + 2)]
    interp = sympy.expand(sympy.interpolate(pts, ns))
    good = sympy.simplify(interp - gk) == 0
    extra = all(gk.subs(ns, m) == mult[m][k] for m in range(1, 5))   # remaining integer points are genuine tests
    ok &= bool(good and extra)
    print(f"   k={k}: g_k(n) = {gk};   interpolated from brute force: {interp};  g_k(0) = {gk.subs(ns,0)};  d g_k/dn(0) = {sympy.diff(gk,ns).subs(ns,0)}  {'OK' if good and extra else 'FAIL'}")

print("\n3. log-divergent example, Q^2 = 1, w = 1:  I(n) + 1/n for n -> 0-")
def I(n, Q2=1.0, w=1.0):
    f = lambda t: np.exp(-t * Q2) * (1.0 / np.tanh(w * t))**n / t
    a = quad(f, 0, 1, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
    b = quad(f, 1, np.inf, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
    return a + b
vals = []
for n in [-0.4, -0.2, -0.1, -0.05, -0.025]:
    v = I(n) + 1 / n; vals.append(v)
    print(f"   n={n:+.3f}:  I(n) = {I(n):.6f},  I(n)+1/n = {v:.6f}")
# finite limit: successive differences shrink ~ linearly in n; Richardson-extrapolated value
lim = 2 * vals[-1] - vals[-2]
good = abs((vals[-1] - vals[-2]) / (vals[-2] - vals[-3]) - 0.5) < 0.1; ok &= good
# independent evaluation of the limit: int dt/t [e^{-tQ^2} - theta(1-t)] - d/dn-free part = -gamma_E (Q^2=1, w=1)
print(f"   extrapolated finite part {lim:.5f};  -gamma_E = {-np.euler_gamma:.5f} (pole 1/n times (w t)^(-n): finite part -gamma_E - ln(Q^2/w))  {'OK' if good and abs(lim+np.euler_gamma)<5e-3 else 'FAIL'}")
ok &= abs(lim + np.euler_gamma) < 5e-3
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
