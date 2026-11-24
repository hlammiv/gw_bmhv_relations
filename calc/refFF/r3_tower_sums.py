"""Referee FF, script 3 (part 2 of the report): one-loop photon 2-point and 4-point local terms for
  zero mode (Weyl, = 1/2 massless Dirac for the gamma5-even part) + tower of Dirac fermions m_k^2 = 2 w k, weights g_k(n)/2,
  all with vector coupling to a 4D photon.   Effective Dirac weights:  g_k(n)/2, k>=0, g_0=1.
Normalization: everything in units  e^2 Y^2/(16 pi^2)  with loop measure d^4l/pi^2; per-Dirac surface terms from r2:
   c0 = 2 L^4/(L^2+m^2)                       (p^2 coefficient of p.Pi.p : photon mass)
   c2 = -(2/3) L^4 (L^2+3m^2)/(L^2+m^2)^3     (p^4 coefficient of p.Pi.p : finite non-transverse p^2 g^{mu nu})
   c4 = c2/8                                  ((a^2)^2 coefficient of int ln((l+a)^2+m^2); Dirac ln det = 2 int ln)
"""
import numpy as np, sys
from scipy.integrate import quad
from scipy.special import gamma as G
ok = True
w = 1.0
def gseq(n, K):
    g = np.zeros(K + 1); g[0] = 1; g[1] = 2 * n
    for k in range(1, K): g[k + 1] = (2 * n * g[k] + (k - 1) * g[k - 1]) / (k + 1)
    return g
def cothn(t, n): return np.exp(-n * np.log(np.tanh(w * t)))
def PT(j, a, n):
    """sum_k g_k /(a + 2 w k)^j  via proper time (= Abel sum where the series diverges)"""
    f = lambda t: t**(j - 1) * np.exp(-t * a) * cothn(t, n)
    s = 20.0 / a
    return (quad(f, 0, s, epsabs=0, epsrel=1e-12, limit=400)[0] + quad(f, s, np.inf, epsabs=0, epsrel=1e-12, limit=400)[0]) / G(j)

print("1. Pauli-Villars conditions as Abel sums:  S0 = sum g_k q^k,  S1 = sum k g_k q^k  at q -> 1")
for n in (-0.5, -1.0, -1.5, -2.5):
    row = []
    for d in (1e-2, 1e-3, 1e-4):
        q = 1 - d; S0 = ((1 + q) / (1 - q))**n; S1 = 2 * n * q / (1 - q * q) * S0
        row.append((S0, S1))
    print(f"   n={n:+.1f}: (S0,S1) at 1-q=1e-2,1e-3,1e-4: " + "  ".join(f"({a:.3e},{b:.3e})" for a, b in row))
print("   -> sum g_k = 0 for n<0;  sum g_k m_k^2 = 0 only for n<-1;  at n=-1 it is -1/2 (x 2w): finite photon mass;  -1<n<0: divergent.")

print("\n2. explicit level sums (sharp 4D cutoff L on unshifted momentum) vs proper-time formula, n=-0.5 (conditionally convergent)")
n = -0.5; K = 6_000_000; g = gseq(n, K); k = np.arange(K + 1); m2 = 2 * w * k
def levsum(terms):
    c = np.cumsum(g * terms); return 0.5 * (c[-1] + c[-2])   # average of consecutive partial sums (alternating tail)
print("    L^2/w     sum g_k c0/2 (explicit)   proper time     sum g_k c2/2 (explicit)   proper time    asymptotic -(1/3)(L^2/w)^n Gamma(2-n)(1+n)")
for L2 in (10.0, 100.0, 1000.0, 10000.0):
    c0 = 2 * L2**2 / (L2 + m2); c2 = -(2 / 3) * L2**2 * (L2 + 3 * m2) / (L2 + m2)**3
    e0 = 0.5 * levsum(c0); e2 = 0.5 * levsum(c2)
    p0 = 0.5 * 2 * L2**2 * PT(1, L2, n)
    p2 = 0.5 * (-(2 / 3)) * (3 * L2**2 * PT(2, L2, n) - 2 * L2**3 * PT(3, L2, n))
    asy = -(1 / 3) * (L2 / w)**n * G(2 - n) * (1 + n)
    good = abs(e0 / p0 - 1) < 1e-5 and abs(e2 / p2 - 1) < 1e-5; ok &= good
    print(f"   {L2:8.0f}   {e0:16.8f}   {p0:16.8f}      {e2:14.9f}   {p2:14.9f}     {asy:12.9f}  {'OK' if good else 'FAIL'}")
print("   single unregulated Weyl mode (k=0 only): photon mass L^2, non-transverse p^2 term -1/3, quartic (a^2)^2 term -1/12; cf. BMHV -(1/3) pbar^2 gbar and e^4Y^4/12.")
print("   with the tower: non-transverse p^2 term and quartic term -> 0 like (L^2/w)^n for every n<0;")
print("   photon-mass term ~ Gamma(1-n) w (L^2/w)^(1+n): vanishes only for n<-1.")
print("\n   proper-time (Abel) values for other n:   [nontransverse p^2 term per Weyl-equivalent, photon mass/w]")
for n2 in (-0.1, -0.5, -1.0, -1.5, -2.5):
    row = []
    for L2 in (1e2, 1e4, 1e6):
        p0 = L2**2 * PT(1, L2, n2); p2 = -(1 / 3) * (3 * L2**2 * PT(2, L2, n2) - 2 * L2**3 * PT(3, L2, n2))
        row.append(f"({p2:+.3e}, {p0:.3e})")
    print(f"   n={n2:+.1f}:  L^2/w=1e2,1e4,1e6: " + "  ".join(row))
q4 = [-(1 / 12) * (3 * L2**2 * PT(2, L2, -0.5) - 2 * L2**3 * PT(3, L2, -0.5)) for L2 in (1e2, 1e4, 1e6)]
print("   four-photon (a^2)^2 coefficient (n=-0.5; bare Weyl-equivalent value -1/12 = c4, since Dirac ln det = 2 int ln):", ["%.3e" % v for v in q4], " -> 0")
print("   NOTE non-commuting limits: at fixed L, n->0 gives back -1/3 and -1/12; the order must be L->oo (true 4D integral) at n<0, then n->0.")

print("\n3. transverse form factor.  Per level (shifted cutoff): T_k = ln((L^2+D_k)/D_k) - L^2/(L^2+D_k), D_k = M^2 + 2wk, M^2 = x(1-x)p^2")
n = -0.5; M2 = 0.7
for L2 in (100.0, 10000.0):
    D = M2 + m2
    ex = levsum(np.log((L2 + D) / D) - L2 / (L2 + D))
    f = lambda t: np.exp(-t * M2) * (-np.expm1(-t * L2)) * cothn(t, n) / t
    pt = quad(f, 0, 1e-3, epsabs=0, epsrel=1e-12, limit=400)[0] + quad(f, 1e-3, 1, epsabs=0, epsrel=1e-12, limit=400)[0] + quad(f, 1, np.inf, epsabs=0, epsrel=1e-12, limit=400)[0] - L2 * PT(1, L2 + M2, n)
    good = abs(ex - pt) < 1e-6; ok &= good
    print(f"   n=-0.5, M^2=0.7w, L^2={L2:.0f}: explicit level sum {ex:.8f}  proper time {pt:.8f}  {'OK' if good else 'FAIL'}")
def I(n, M2):
    f = lambda t: np.exp(-t * M2) * cothn(t, n) / t
    return quad(f, 0, 1e-6, epsabs=0, epsrel=1e-13, limit=400)[0] + quad(f, 1e-6, 1e-2, epsabs=0, epsrel=1e-13, limit=400)[0] + quad(f, 1e-2, 1, epsabs=0, epsrel=1e-13, limit=400)[0] + quad(f, 1, np.inf, epsabs=0, epsrel=1e-13, limit=400)[0]
print(f"   L->oo limit I(n=-0.5, 0.7) = {I(-0.5,0.7):.8f}  (finite: the transverse part is regulated for all n<0)")
print("\n   Pi(p^2) = (e^2Y^2/24pi^2) * [ -6 J(n,p^2) ],  J = int_0^1 dx x(1-x) I(n, x(1-x)p^2);   claim: -6J = 1/n + gamma_E + ln(p^2/w) - 5/3 + O(n)")
def J(n, p2):
    return quad(lambda x: x * (1 - x) * I(n, x * (1 - x) * p2), 0, 1, epsabs=0, epsrel=1e-10)[0]
print("     n        p^2/w    -6J - 1/n        gamma+ln(p^2/w)-5/3     diff      diff/n")
for p2 in (0.3, 1.0, 5.0, 40.0):
    for n in (-0.04, -0.02, -0.01):
        v = -6 * J(n, p2) - 1 / n; ex = np.euler_gamma + np.log(p2 / w) - 5 / 3
        print(f"   {n:+.3f}   {p2:6.1f}   {v:+.7f}       {ex:+.7f}        {v-ex:+.2e}  {(v-ex)/n:+.5f}")
        if n == -0.01: ok &= abs(v - ex) < 0.05
# slope in ln p^2 at n -> 0-
n = -0.005; s = (-6 * J(n, 2.0) + 6 * J(n, 1.0)) / np.log(2.0)
print(f"   coefficient of ln p^2 in -6J at n=-0.005: {s:.5f}  (1 = one Weyl fermion, 2 = one Dirac)")
ok &= abs(s - 1) < 0.02
print("   O(n) remainder diff/n depends on p^2/w non-polynomially (last column): it matters only against 1/n poles, i.e. from two loops on.")
print("\n4. pole structure of the transverse part:  I(n,M^2) vs Gamma(-n)(M^2/w)^n  (leading), M^2 = w")
for n in (-2.5, -1.5, -1.0, -0.5, -0.1, -0.01):
    print(f"   n={n:+.2f}: I = {I(n,1.0):+.6f}   Gamma(-n) = {G(-n):+.6f}")
print("   analytic for Re n<0, simple pole at n=0 with residue -1 (per ln); no other singularity on the regulating side.")
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)
