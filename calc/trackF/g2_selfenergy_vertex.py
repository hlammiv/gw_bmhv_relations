"""G2: one-loop zero-mode self-energy and zero-transfer vertex with a (4+n)-dimensional photon, n real.

Conventions (note Sec. 6):  Sigma_00(p) = -i e^2 pslash A(p^2),   Lambda^mu_00(p,p) = i e^2 [ gamma^mu L1(p^2) + p^mu pslash L2 ].
Ward identity Lambda^mu = -dSigma/dp_mu  <=>  L1 = A  (gamma^mu coefficient; this is where BMHV has (5+xi)/6).
Proper-time representations (s: photon, t: fermion; tau(t) = (1-exp(-2wt))/(2w) from the Poisson form factors;
(4 pi)^(-2-n/2) stripped):
   A  = int ds dt  s (s+t)^-3 (s+tau)^(-n/2) E [2 + n e^{-2wt}]
   L1 = int ds dt  t (s+t)^-2 (s+tau)^(-n/2) E { [1/(s+t) + s^2 p^2/(s+t)^2][2 + n e^{-2wt}]
                                                 + n tau'/(s+tau) + n e^{-2wt}[2w + (n/2) tau'/(s+tau)] }
   E = exp(-s t p^2/(s+t)),  tau' = e^{-2wt}.   The terms in the last line come from chirality-flipping (mass) insertions
   on the internal line: they are n x (1/n) and are exactly what BMHV with a sterile partner lacks.
Tests:
 (a) no-defect limit w -> 0 against the closed form of ordinary DR QED in d = 4+n (validates the machinery).
 (b) L1 = A at finite n (-0.6, -0.3) and several w: two different integrals, equal only if the bookkeeping is right.
 (c) n -> 0-:  A + 2/n -> -gamma_E - ln(p^2) + 1, independent of w (plain DR value); the O(n) slope depends on w.
 (d) BMHV benchmark with the same integrator: sterile partner, no defect; the missing khat^2 gamma^mu term gives
     L1 - A -> 1 in Feynman gauge and the gauge term -(1-xi)/6: total (5+xi)/6.
 (e) gauge-parameter part of A with the defect (n>0 side): equals the DR closed form up to O(n); total pole -2 xi/n.
"""
import sys
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma as G, beta as Bt

P2 = 1.0
def I2(g, n):
    """int_0^1 dx int_0^inf drho rho^(-1-n/2) g(rho,x),  n<0; g smooth at rho=0 and containing exp(-rho x(1-x) p^2).
    Inner variable y = rho x(1-x) p^2 so that the exponential is exp(-y) uniformly in x."""
    nu = -n / 2
    def inner(x):
        a = x * (1 - x) * P2
        gy = lambda y: g(y / a, x)
        g0 = g(1e-14, x)
        i1 = quad(lambda y: y**(nu - 1) * (gy(y) - g0), 0, 1, epsabs=1e-13, epsrel=1e-11, limit=200)[0]
        i2 = quad(lambda y: y**(nu - 1) * gy(y), 1, 12, epsabs=1e-13, epsrel=1e-11, limit=200)[0]
        i3 = quad(lambda y: y**(nu - 1) * gy(y), 12, 80, epsabs=1e-13, epsrel=1e-11, limit=200)[0]
        return a**(-nu) * (i1 + g0 / nu + i2 + i3)
    return sum(quad(inner, lo, hi, epsabs=1e-11, epsrel=1e-10, limit=200)[0] for lo, hi in ((0, 1e-3), (1e-3, 0.5), (0.5, 1 - 1e-3), (1 - 1e-3, 1)))

def tau_over_rho(r, x, w):
    t = r * (1 - x)
    return (1 - x) if w * t < 1e-9 else -np.expm1(-2 * w * t) / (2 * w * r)

def gA(n, w, p2):
    def g(r, x):
        tr = tau_over_rho(r, x, w)
        return x * (x + tr)**(-n / 2) * np.exp(-r * x * (1 - x) * p2) * (2 + n * np.exp(-2 * w * r * (1 - x)))
    return g

def gL(n, w, p2, sterile=False):
    def g(r, x):
        tr = tau_over_rho(r, x, w); ex = np.exp(-2 * w * r * (1 - x))
        kin = (1 + r * x * x * p2) * (2 + (0 if sterile else n * ex))
        mass = 0 if sterile else n * ex / (x + tr) + n * ex * (2 * w * r + (n / 2) * ex / (x + tr))
        return (1 - x) * (x + tr)**(-n / 2) * np.exp(-r * x * (1 - x) * p2) * (kin + mass)
    return g

ok = True; p2 = P2
print("(a) no-defect limit (w=1e-7) vs ordinary DR QED closed form  A_DR = (2+n) Gamma(-n/2) B(2+n/2,1+n/2) (p^2)^(n/2)")
for n in (-0.6, -0.3):
    num = I2(gA(n, 1e-7, p2), n); cl = (2 + n) * G(-n / 2) * Bt(2 + n / 2, 1 + n / 2)
    good = abs(num / cl - 1) < 1e-6; ok &= good
    print(f"   n={n}: numeric {num:.8f}  closed {cl:.8f}  {'OK' if good else 'FAIL'}")

print("\n(b) Ward identity L1 = A with the defect (two different integrals)")
for n in (-0.6, -0.3):
    for w in (0.3, 1.0, 5.0):
        a = I2(gA(n, w, p2), n); l = I2(gL(n, w, p2), n)
        good = abs(l / a - 1) < 2e-6; ok &= good
        print(f"   n={n:+.1f} w/p^2={w:3.1f}:  A = {a:.8f}   L1 = {l:.8f}   L1/A-1 = {l/a-1:+.1e}  {'OK' if good else 'FAIL'}")

print("\n(c) n -> 0-:  A + 2/n  vs plain-DR value  -gamma_E - ln p^2 + 1 = %.6f  (4 pi stripped)" % (1 - np.euler_gamma))
fin = {}
for w in (0.3, 1.0, 5.0):
    row = []
    for n in (-0.2, -0.1, -0.05):
        row.append(I2(gA(n, w, p2), n) + 2 / n)
    ext = row[2] + (row[2] - row[1]) + ((row[2] - row[1]) - (row[1] - row[0]) / 2) * 2 / 3   # Richardson in n (halving)
    fin[w] = ext
    slope = (row[2] - row[1]) / 0.05
    print(f"   w/p^2={w:3.1f}:  n=-0.2,-0.1,-0.05: {row[0]:.6f} {row[1]:.6f} {row[2]:.6f}   extrapolated {ext:.5f}   slope dA/dn ~ {slope:+.4f}")
good = all(abs(v - (1 - np.euler_gamma)) < 3e-3 for v in fin.values()); ok &= good
print("   finite part independent of w and equal to the DR value:", 'OK' if good else 'FAIL')

print("\n(d) BMHV benchmark (sterile partner, no defect): remainder L1 - A in Feynman gauge, and gauge term")
for n in (-0.2, -0.1, -0.05):
    rem = I2(gL(n, 1e-7, p2, sterile=True), n) - I2(lambda r, x: x * np.exp(-r * x * (1 - x) * p2) * 2, n)
    # gauge part: (1-xi) * int ds dt s t (s+t)^(-4-n/2) (-n/2) E  ->  +1/6 (relative sign to the Feynman remainder: opposite)
    gg = I2(lambda r, x: x * (1 - x) * (-n / 2) * np.exp(-r * x * (1 - x) * p2), n)
    print(f"   n={n:+.2f}:  Feynman remainder {rem:.5f}   gauge coefficient {gg:.5f}  -> (5+xi)/6 = {rem:.4f} - (1-xi)*{gg:.4f}")
good = abs(rem - 1) < 0.06 and abs(gg - 1 / 6) < 0.02; ok &= good
remx = [I2(gL(n, 1e-7, p2, sterile=True), n) - I2(lambda r, x: x * np.exp(-r * x * (1 - x) * p2) * 2, n) for n in (-0.02, -0.01)]
ggx = [I2(lambda r, x, n=n: x * (1 - x) * (-n / 2) * np.exp(-r * x * (1 - x) * p2), n) for n in (-0.02, -0.01)]
e1 = 2 * remx[1] - remx[0]; e2 = 2 * ggx[1] - ggx[0]
good = abs(e1 - 1) < 2e-3 and abs(e2 - 1 / 6) < 5e-4; ok &= good
print(f"   extrapolated n->0: Feynman {e1:.5f} (expected 1 = (5+xi)/6 at xi=1), gauge {e2:.5f} (expected 1/6)  {'OK' if good else 'FAIL'}")

print("\n(e) gauge-parameter part of A with the defect, n>0:  A_xi = int ds dt s^2 (s+t)^-3 p^2 (s+tau)^(-n/2) E")
def Axi(n, w):
    # y = rho x(1-x)p^2 ; t = rho(1-x) = y/(x p^2) ; tau/rho = tau(t) x(1-x)p^2/y ; and 1-x = u^(2/n) absorbs (1-x)^(n/2-1)
    def reduced(u):
        omx = u**(2 / n); x = 1 - omx
        def f(y):
            t = y / (x * p2)
            tr = -np.expm1(-2 * w * t) / (2 * w) * x * omx * p2 / y
            return y**(-n / 2) * (x + tr)**(-n / 2) * np.exp(-y)
        yint = quad(f, 0, 1, epsrel=1e-12, limit=200)[0] + quad(f, 1, 12, epsrel=1e-12, limit=200)[0] + quad(f, 12, 80, epsrel=1e-12, limit=200)[0]
        return x * x * p2 * (x * p2)**(n / 2 - 1) * yint * (2 / n)
    return quad(reduced, 0, 1 - 1e-12, epsabs=1e-12, epsrel=1e-10, limit=400)[0]
for n in (0.4, 0.2):
    cl = G(1 - n / 2) * Bt(2 + n / 2, n / 2)
    vals = [Axi(n, w) for w in (1e-7, 1.0, 5.0)]
    good = abs(vals[0] / cl - 1) < 1e-5; ok &= good
    print(f"   n={n}: DR closed form {cl:.6f} (pole 2/n = {2/n:.3f});  numeric w=1e-7: {vals[0]:.6f}, w=1: {vals[1]:.6f}, w=5: {vals[2]:.6f};  (A_xi(w)-A_xi(0))/n = {(vals[1]-vals[0])/n:+.4f}, {(vals[2]-vals[0])/n:+.4f}  {'OK' if good else 'FAIL'}")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
