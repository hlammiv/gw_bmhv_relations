"""Track B, Sec. 4-5: the ABJ anomaly as the matrix element of the evanescent operator, at O(A^2).

Conventions: Euclidean, S = int psibar D_A psi, D_A = gamma.(d + i e A), weight e^{-S}, g5 = g1g2g3g4,
tr[g5 g_mu g_nu g_rho g_sigma] = 4 eps_{mu nu rho sigma}, tr 1 = 4.  External A and momenta are 4-dimensional.
Ohat = psibar {g5,D_A} psi = 2 psibar g5 Dhat-slash psi,   X(x) := <Ohat(x)>_A = -tr[{g5,D_A} S_A](x,x).
Bare Ward identity (zero Jacobian in DR):  d_mu <psibar gbar^mu g5 psi> = X.
Target: X = -(e^2/16 pi^2) eps_{mu nu rho sigma} F_{mu nu} F_{rho sigma} = 2 a(x), a(x) = Fujikawa density.

A. pointwise (in the loop momentum) reduction of the BMHV triangle trace, explicit matrices, n = 2, 4:
     tr[g5 (i phat-slash) S(p+k1+k2) (ie A2-slash) S(p+k1) (ie A1-slash) S(p)]
        = phat^2 (ie/2)^2 tr[g5 sF2 sF1] / (D1 D2 D3),      sF_j = i (k_j-slash A_j-slash - A_j-slash k_j-slash)
   with tr[g5 sF2 sF1] = -4 eps(F2,F1)  [F_j = i(k_j A_j - A_j k_j)], i.e. the only numerator is the evanescent phat^2.
B. the algebraic vertex identity behind the Ward identity and the vanishing of the 'bubble' remainders.
C. the d-dimensional integral: closed form, its eps->0 limit, and the two-step route
     int d^dp = int dmu_eps(phat) int d^4 pbar   (massive 4D triangle integrated over the 'mass' with the DR measure).
D. Fujikawa density with regulator function 1/(1+s) and with exp(-s): same coefficient (sympy).
E. assembly of the coefficient.
"""
import numpy as np, sympy as sp
from bmhv import Alg, eps4

rng = np.random.default_rng(3); e = 0.7
print("A. pointwise trace reduction")
for n in (2, 4):
    al = Alg(n); worst = 0; worst_eps = 0
    for _ in range(40):
        p = rng.normal(size=4 + n)
        k1 = np.r_[rng.normal(size=4), np.zeros(n)]; k2 = np.r_[rng.normal(size=4), np.zeros(n)]
        A1 = rng.normal(size=4) + 1j * rng.normal(size=4); A2 = rng.normal(size=4) + 1j * rng.normal(size=4)
        ph = al.hat(p[4:]); ph2 = p[4:] @ p[4:]
        lhs = al.tr4(al.g5 @ (1j * ph) @ al.S(p + k1 + k2) @ (1j * e * al.bar(A2)) @ al.S(p + k1) @ (1j * e * al.bar(A1)) @ al.S(p))
        sF = lambda k, A: 1j * (al.bar(k[:4]) @ al.bar(A) - al.bar(A) @ al.bar(k[:4]))
        D1, D2, D3 = p @ p, (p + k1) @ (p + k1), (p + k1 + k2) @ (p + k1 + k2)
        trsig = al.tr4(al.g5 @ sF(k2, A2) @ sF(k1, A1))
        rhs = ph2 * (1j * e / 2) ** 2 * trsig / (D1 * D2 * D3)
        worst = max(worst, abs(lhs - rhs) / abs(rhs))
        # tr[g5 sF2 sF1] = 4 eps_{mu nu rho sigma} F2_{mu nu} F1_{rho sigma}, F_{mu nu} = i(k_mu A_nu - k_nu A_mu)
        epsFF = sum(4 * eps4(*[np.eye(4)[i] for i in (m, nn, r, s)]) * (1j * (k2[m] * A2[nn] - k2[nn] * A2[m])) * (1j * (k1[r] * A1[s] - k1[s] * A1[r]))
                    for m in range(4) for nn in range(4) for r in range(4) for s in range(4) if len({m, nn, r, s}) == 4)
        worst_eps = max(worst_eps, abs(trsig - epsFF) / abs(epsFF))
    print(f"   n={n}: max rel. deviation of trace identity {worst:.1e};  tr[g5 sF sF] = 4 eps F F: {worst_eps:.1e}")
    assert worst < 1e-10 and worst_eps < 1e-10

print("B. vertex identity  i qbar-slash g5 = D(p+q) g5 + g5 D(p) - 2 i g5 phat-slash   (q 4-dim) and bubble remainder")
for n in (2, 4):
    al = Alg(n); w = 0; wb = 0
    for _ in range(40):
        p = rng.normal(size=4 + n); q = np.r_[rng.normal(size=4), np.zeros(n)]
        lhs = 1j * al.bar(q[:4]) @ al.g5
        rhs = 1j * al.sl(p + q) @ al.g5 + al.g5 @ (1j * al.sl(p)) - 2j * al.g5 @ al.hat(p[4:])
        w = max(w, np.abs(lhs - rhs).max())
        # bubble: tr[g5 gbar^nu S(p) gbar^rho S(p+k)] = -4 eps^{nu rho a b} p_a k_b /(p^2 (p+k)^2) up to sign -> integrates to eps(nu,rho,k,k)=0
        k = q
        for nu in range(4):
            for rho in range(4):
                t = al.tr4(al.g5 @ al.g[nu] @ al.S(p) @ al.g[rho] @ al.S(p + k))
                pred = -4 * eps4(np.eye(4)[nu], p[:4], np.eye(4)[rho], k[:4]) / ((p @ p) * ((p + k) @ (p + k)))
                wb = max(wb, abs(t - pred))
    print(f"   n={n}: vertex identity {w:.1e};  bubble trace = -4 eps(nu,p,rho,k)/(D D') [linear in p -> integral ~ eps(nu,k,rho,k)=0]: {wb:.1e}")
    assert w < 1e-12 and wb < 1e-12

print("C. the integral  J(eps) = int d^dp/(2pi)^d phat^2/(D1 D2 D3)")
from scipy import integrate, special
k1 = np.array([0.3, -1.1, 0.7, 0.4]); k2 = np.array([-0.8, 0.2, 0.5, 1.3]); k12 = k1 + k2
def Delta(x, y):   # Feynman: x on D2 (p+k1), y on D3 (p+k1+k2), 1-x-y on D1
    P = x * k1 + y * k12
    return x * k1 @ k1 + y * k12 @ k12 - P @ P
# Gauss-Legendre on the simplex (Duffy map x=u, y=(1-u)v) with endpoint-clustering u=sin^2, vectorised
_t, _w = np.polynomial.legendre.leggauss(160)
_th = (np.pi / 4) * (_t + 1); _u = np.sin(_th) ** 2; _wu = (np.pi / 4) * _w * np.sin(2 * _th)
_X, _Vv = np.meshgrid(_u, _u, indexing="ij"); _Y = (1 - _X) * _Vv; _W = np.outer(_wu, _wu) * (1 - _X)
_P = _X[..., None] * k1 + _Y[..., None] * k12
_DEL = _X * (k1 @ k1) + _Y * (k12 @ k12) - np.einsum("...i,...i", _P, _P)
simplex_D = lambda F: float(np.sum(_W * F(_DEL)))       # int over simplex of F(Delta(x,y))
assert abs(simplex_D(lambda D: 1 + 0 * D) - 0.5) < 1e-12
def J_exact(eps):  # = (n/d) int l^2/(l^2+Delta)^3 with Feynman parameters (shift is 4-dimensional), n = -2 eps
    return -special.gamma(1 + eps) / (2 * (4 * np.pi) ** (2 - eps)) * simplex_D(lambda D: 2 * D ** (-eps))
def I3_4D(s):      # massive 4D scalar triangle int d^4p/(2pi)^4 1/((p^2+s)((p+k1)^2+s)((p+k12)^2+s)), mass^2 = s
    return simplex_D(lambda D: 2 / (32 * np.pi ** 2 * (D + s)))
def J_twostep(eps):  # (4pi)^eps/Gamma(-eps) int_0^oo ds s^(-1-eps) [s I3(s)],  s = e^t
    f = lambda t: np.exp((1 - eps) * t) * I3_4D(np.exp(t))
    val = sum(integrate.quad(f, a, b, epsabs=1e-13, epsrel=1e-10, limit=200)[0] for a, b in ((-60, -5), (-5, 5), (5, 30), (30, 60 / eps)))
    return (4 * np.pi) ** eps / special.gamma(-eps) * val
for eps in (0.5, 0.25):
    a, b = J_exact(eps), J_twostep(eps)
    print(f"   eps={eps:.2f}: closed form {a:+.10f}   two-step (massive 4D triangle x DR mass measure) {b:+.10f}")
    assert abs(a / b - 1) < 1e-6
for eps in (1e-2, 1e-4, 1e-6):
    print(f"   eps={eps:g}: 32 pi^2 J = {32 * np.pi ** 2 * J_exact(eps):+.8f}")
assert abs(32 * np.pi ** 2 * J_exact(1e-6) + 1) < 1e-4
print("   decoupling limit: 32 pi^2 * s*I3(s) at s=1e2,1e4,1e6: " + ", ".join(f"{32 * np.pi**2 * s * I3_4D(s):.6f}" for s in (1e2, 1e4, 1e6)), "(-> 1);  s*I3 at s=1e-6:", f"{1e-6 * I3_4D(1e-6):.1e}", "(-> 0)")
print("   => J(0) = g(0) - g(oo) = 0 - 1/(32 pi^2), g(s) = s I3(s): minus the Pauli-Villars decoupling limit")

print("D. Fujikawa density, O(F^2) coefficient for two regulator functions (4D)")
M, r = sp.symbols('M r', positive=True)
vol4 = 2 * sp.pi ** 2 / (2 * sp.pi) ** 4        # int d^4p/(2pi)^4 = vol4 * int r^3 dr
c_res = sp.integrate(vol4 * r ** 3 * M ** 2 / (r ** 2 + M ** 2) ** 3, (r, 0, sp.oo))        # M^2 G Sigma G Sigma G
c_exp = sp.Rational(1, 2) / M ** 4 * sp.integrate(vol4 * r ** 3 * sp.exp(-r ** 2 / M ** 2), (r, 0, sp.oo))
print("   int M^2/(p^2+M^2)^3 =", sp.simplify(c_res), ";  (1/2M^4) int exp(-p^2/M^2) =", sp.simplify(c_exp))
assert sp.simplify(c_res - sp.Rational(1, 32) / sp.pi ** 2) == 0 and sp.simplify(c_exp - c_res) == 0

print("E. assembly")
es = sp.symbols('e', positive=True); epsFF = sp.symbols('epsFF')   # epsFF = eps_{mnrs} F_mn F_rs
# a(x) = c * tr[g5 Sigma Sigma], Sigma = (ie/2) g_m g_n F_mn  ->  tr = (ie/2)^2 * 4 epsFF
a = c_res * (sp.I * es / 2) ** 2 * 4 * epsFF
# X = -2 tr[g5 dhat-slash S_A] = -2 * int phat^2 (ie/2)^2 tr[g5 sF sF]/(D1D2D3) = -2 * J(0) * (ie/2)^2 * 4 epsFF
X = -2 * (-sp.Rational(1, 32) / sp.pi ** 2) * (sp.I * es / 2) ** 2 * 4 * epsFF
print("   a(x) =", sp.simplify(a), "   X =", sp.simplify(X), "   X - 2a =", sp.simplify(X - 2 * a))
assert sp.simplify(X + es ** 2 * epsFF / (16 * sp.pi ** 2)) == 0 and sp.simplify(X - 2 * a) == 0
print("   d_mu <j5^mu> = X = -(e^2/16 pi^2) eps F F  [|coefficient| = textbook ABJ value e^2/(16 pi^2)]")
print("ALL ANOMALY CHECKS PASSED")
