"""B2: integrated zero-mode self-energy, photon in 4+n dimensions (theory B), general xi.

Convention: Sigma_00(p) = -i e^2 pslash (4 pi)^(-2-n/2) [A_F + A_xi],  Euclidean, Feynman part A_F, gauge part A_xi.
From the fixed-momentum closed forms C1, C2 of b1 (Feynman state projected on <0|; gauge state projected on <0|):
   A_F  = int ds dt  s (s+t)^-3 (s+tau)^(-n/2) E (2 + n u),                 u = e^{-2wt}, tau = (1-u)/2w,
   A_xi = (1-xi) int ds dt  s^2 p^2 (s+t)^-3 (s+tau)^(-n/2) E,              E = exp(-s t p^2/(s+t)).
DR (no defect, w -> 0): A_F^DR = (2+n) Gamma(-n/2) B(2+n/2,1+n/2) (p^2)^(n/2),  A_xi^DR = (1-xi) Gamma(1-n/2) B(2+n/2,n/2) (p^2)^(n/2).

Tests
 (a) D_F = A_F - A_F^DR and D_xi = A_xi - A_xi^DR (convergent integrals for -2<n<2) at n = -0.1, -0.05, +0.05, +0.1:
     D/n finite and continuous through n = 0  =>  Sigma_00 = DR QED value + O(n) for every xi.
 (b) Explicit tower sums ("mode sums") instead of proper time for the transverse part:
     A_F = int d^n khat [sum_N P_N(lambda) (2 J(khat^2, 2wN) + n J(khat^2, 2w(N+1)))],
     J(a, m^2) = 4D integral (Feynman parameter, ln Delta form), the n-dimensional khat integral done radially
     with one subtraction (valid for -2<n<0) or, at n = 1, as an ordinary 1D integral of the difference to DR.
     Compared with the proper-time numbers at n = -0.5, -1.0 (full A_F) and n = 1 (A_F - A_F^DR, Kaplan wall).
 (c) Laurent expansion of the DR values (sympy): pole and finite part for general xi.
"""
import sys
import numpy as np
import sympy as sy
from scipy.integrate import quad
from scipy.special import gamma as Gm, beta as Bt, gammaln
from scipy.stats import poisson
from tf2_pt import tau, int_xT, gl_nodes

ok = True
def report(name, val, ref, tol):
    global ok
    good = abs(val - ref) < tol; ok &= good
    print(f"   {name}: {val:.10f}  vs  {ref:.10f}   diff {val-ref:+.1e}  {'OK' if good else 'FAIL'}", flush=True)

p2 = 1.0

def AF_DR(n): return (2 + n) * Gm(-n / 2) * Bt(2 + n / 2, 1 + n / 2) * p2**(n / 2)
def Axi_DR(n): return Gm(1 - n / 2) * Bt(2 + n / 2, n / 2) * p2**(n / 2)       # per unit (1 - xi)

def fF(n, w, sub):
    def f(x, T):
        s, t = x * T, (1 - x) * T; u = np.exp(-2 * w * t); E = np.exp(-x * (1 - x) * T * p2)
        val = (s + tau(t, w))**(-n / 2) * (2 + n * u)
        if sub: val -= (2 + n) * T**(-n / 2)
        return x / T * E * val
    return f

def fxi(n, w, sub):
    def f(x, T):
        s, t = x * T, (1 - x) * T; E = np.exp(-x * (1 - x) * T * p2)
        val = (s + tau(t, w))**(-n / 2)
        if sub: val -= T**(-n / 2)
        return x * x * p2 * E * val
    return f

print("(a) defect minus DR, two-sided in n   [D(n)/n must be finite and continuous at n = 0]")
slopes = {}
for w in (0.3, 1.0, 5.0):
    rowF, rowX = [], []
    for n in (-0.1, -0.05, 0.05, 0.1):
        rowF.append(int_xT(fF(n, w, True)) / n); rowX.append(int_xT(fxi(n, w, True)) / n)
    print(f"   w/p^2 = {w}:  D_F/n  = " + "  ".join(f"{v:+.5f}" for v in rowF) + "   D_xi/n = " + "  ".join(f"{v:+.5f}" for v in rowX))
    # linear extrapolation from each side: the two must agree (=> D(0) = 0, D'(0) finite)
    lm = 2 * rowF[1] - rowF[0]; lp = 2 * rowF[2] - rowF[3]; xm = 2 * rowX[1] - rowX[0]; xp = 2 * rowX[2] - rowX[3]
    good = abs(lm - lp) < 0.02 * max(1, abs(lm)) and abs(xm - xp) < 0.02 * max(1, abs(xm)); ok &= good
    print(f"      extrapolated D_F'(0): {lm:+.4f} (n<0), {lp:+.4f} (n>0);  D_xi'(0): {xm:+.4f}, {xp:+.4f}   {'OK' if good else 'FAIL'}")
    slopes[w] = (lm, xm)

print("\n(b) explicit tower sums for the transverse part (no proper time in khat or in the levels)")
xg, wg = gl_nodes(600)
def J(a, m2):
    """(4pi)^2 int d^4k/(2pi)^4 (q.p/p^2)/((k^2+a)(q^2+m^2)) without its constant: -int dx (1-x) ln Delta,
    Delta = x(1-x)p^2 + (1-x) a + x m^2 (vectorised in m2)."""
    m2 = np.atleast_1d(m2)[:, None]
    D = xg * (1 - xg) * p2 + (1 - xg) * a + xg * m2
    return -(np.log(D) * (1 - xg) * wg).sum(axis=1)
def tower(kap, n, w):
    """sum_N P_N(lambda) [2 J(kap, 2wN) + n J(kap, 2w(N+1))],  lambda = kap/2w"""
    lam = kap / (2 * w)
    lo = int(max(0, np.floor(lam - 12 * np.sqrt(lam + 1) - 5))); hi = int(np.ceil(lam + 12 * np.sqrt(lam + 1) + 10))
    N = np.arange(lo, hi + 1); P = poisson.pmf(N, lam) if lam > 0 else (N == 0).astype(float)
    return np.sum(P * (2 * J(kap, 2 * w * N) + n * J(kap, 2 * w * (N + 1))))
def J2(a, m2):
    """d^2 J / d(m^2)^2 = int dx (1-x) x^2 / Delta^2"""
    D = xg * (1 - xg) * p2 + (1 - xg) * a + xg * m2
    return ((1 - xg) * xg**2 / D**2 * wg).sum()
def tower_asym(kap, n, w):
    """Poisson average to second order: mean m^2 = kap (+2w), variance (2w)^2 lambda = 2 w kap; error O(w^2/kap^2)"""
    var = 2 * w * kap
    return (2 * (J(kap, kap)[0] + 0.5 * var * J2(kap, kap)) + n * (J(kap, kap + 2 * w)[0] + 0.5 * var * J2(kap, kap + 2 * w)))

def logint(h, ylo, yhi, step=2.0):
    """int over kappa = e^y of h(kappa) d kappa, in pieces of length step"""
    edges = np.append(np.arange(ylo, yhi, step), yhi)
    return sum(quad(lambda y: h(np.exp(y)) * np.exp(y), edges[i], edges[i + 1], epsabs=1e-13, epsrel=1e-10, limit=200)[0]
               for i in range(len(edges) - 1))

def AF_modesum(n, w, kmax=4e3):
    f0 = tower(0.0, n, w)
    g = lambda kap: kap**(n / 2 - 1) * (tower(kap, n, w) - f0)
    main = logint(g, -40.0, np.log(kmax))
    ga = lambda kap: kap**(n / 2 - 1) * (tower_asym(kap, n, w) - f0)     # tail: Poisson mean, error O(w/kap)
    tail = logint(ga, np.log(kmax), 40.0 / abs(n) * 2 + 40, step=4.0)
    return (main + tail) / Gm(n / 2)

for n, w in ((-0.5, 1.0), (-1.0, 1.0), (-1.0, 0.3)):
    ms = AF_modesum(n, w); pt = int_xT(fF(n, w, False), vmin=-min(700.0, 60.0 / abs(n)))
    report(f"n = {n}, w = {w}: A_F (mode sum)  vs  proper time", ms, pt, 1e-4 * max(1, abs(pt)))

# n = 1: Kaplan wall, ordinary 1D khat integral of the difference to DR (convergent although each piece diverges)
def diff_n1(w, kmax=4e3):
    g = lambda kap: kap**(-0.5) * (tower(kap, 1.0, w) - 3 * J(kap, kap)[0])
    main = logint(g, -40.0, np.log(kmax))
    ga = lambda kap: kap**(-0.5) * (tower_asym(kap, 1.0, w) - 3 * J(kap, kap)[0])
    tail = logint(ga, np.log(kmax), 120.0, step=4.0)
    return (main + tail) / np.sqrt(np.pi)
for w in (0.5, 2.0):
    ms = diff_n1(w); pt = int_xT(fF(1.0, w, True))
    report(f"n = 1 (Kaplan wall), w = {w}: A_F - A_F^DR (mode sum) vs proper time", ms, pt, 1e-4 * max(1, abs(pt)))

print("\n(c) DR values, Laurent series in n (sympy)")
nn, xi, L = sy.symbols('n xi L')     # L = ln p^2
AF = (2 + nn) * sy.gamma(-nn / 2) * sy.gamma(2 + nn / 2) * sy.gamma(1 + nn / 2) / sy.gamma(3 + nn) * sy.exp(nn * L / 2)
AX = (1 - xi) * sy.gamma(1 - nn / 2) * sy.gamma(2 + nn / 2) * sy.gamma(nn / 2) / sy.gamma(2 + nn) * sy.exp(nn * L / 2)
serF = sy.series(AF, nn, 0, 1).removeO(); serX = sy.series(AX, nn, 0, 1).removeO()
tot = sy.simplify(sy.expand(serF + serX))
print("   A_F^DR  =", sy.simplify(serF))
print("   A_xi^DR =", sy.simplify(serX))
print("   total   =", sy.collect(sy.expand(tot), [nn, xi]))
num = float((serF + serX).subs({nn: -0.001, xi: 3, L: 0.4}))
ref = float((AF + AX).subs({nn: -0.001, xi: 3, L: 0.4}))
report("series vs exact DR at n = -0.001 (xi = 3, ln p^2 = 0.4), O(n) dropped", num, ref, 1e-2)
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
