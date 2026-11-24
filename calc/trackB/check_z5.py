"""Track B, Sec. 7: one-loop insertion of the evanescent operator Ohat = 2 psibar g5 Dhat-slash psi into the
fermion two-point function (massless QED, Feynman gauge, off-shell 4-dim external momenta p -> p' = p+q).

Feynman rules (weight e^{-S}, S = psibar gamma.(d+ieA) psi + ...): fermion propagator S(l) = -i lslash/l^2,
photon propagator delta_{mu nu}/k^2 (d-dimensional), QED vertex -ie gamma^mu,
operator vertices: 2 i g5 lhat-slash (fermion bilinear, l = fermion loop momentum) and 2 i e g5 ghat^mu (with photon).
Diagrams:  A = int (-ie g^mu) S(p'+k) [2i g5 khat-slash] S(p+k) (-ie g_mu) / k^2
           B = int [2ie g5 ghat^a] S(p+k) (-ie ghat_a) / k^2 ,   C = int (-ie ghat_a) S(p'+k) [2ie g5 ghat^a] / k^2
Step 1 (explicit matrices, n = 2,4): gamma algebra after averaging over the direction of khat.
Step 2 (sympy): d-dimensional integrals and the eps -> 0 limit.
Result: A + B + C = (alpha/pi) * i g5 qslash = (alpha/pi) * [tree vertex of d_mu(psibar gbar^mu g5 psi)],
i.e. a LOCAL, NON-evanescent operator;  equivalently Z5 = 1 - alpha/pi (= 1 - 4 C_F a_s of Trueman/Larin for C_F=1).
"""
import numpy as np, sympy as sp
from bmhv import Alg

rng = np.random.default_rng(5)
print("Step 1: gamma algebra (khat^a khat^b -> khat^2 delta^{ab}/n under the integral)")
for n in (2, 4):
    al = Alg(n); g5 = al.g5; d = 4 + n
    P = rng.normal(size=4); Pp = rng.normal(size=4); q = Pp - P; k2hat = 1.7
    Pb, Ppb = al.bar(P), al.bar(Pp)
    # diagram A numerator: sum_mu g^mu (P'+khat) g5 khat (P+khat) g_mu ; terms odd in khat drop, quadratic terms averaged
    NA = np.zeros_like(g5)
    for a in range(n):
        kh = al.g[4 + a] * np.sqrt(k2hat / n) * np.sqrt(n)   # unit direction e_a scaled so that sum_a (1/n) -> average
        quad_terms = Ppb @ g5 @ kh @ kh + kh @ g5 @ kh @ Pb   # the O(khat^2) part of (P'+kh) g5 kh (P+kh)
        NA += sum(al.g[m] @ quad_terms @ al.g[m] for m in range(d)) / n
    predA = -k2hat * (2 - n) * g5 @ al.bar(q)
    # diagram B, C numerators
    NB = sum(g5 @ al.g[4 + a] @ Pb @ al.g[4 + a] for a in range(n)); predB = -n * g5 @ Pb
    NC = sum(al.g[4 + a] @ Ppb @ g5 @ al.g[4 + a] for a in range(n)); predC = -n * Ppb @ g5
    # odd terms vanish identically on averaging (khat -> -khat); check the cubic/linear pieces are odd
    errs = [np.abs(NA - predA).max(), np.abs(NB - predB).max(), np.abs(NC - predC).max()]
    print(f"   n={n}: |N_A + khat^2 (2-n) g5 qslash| = {errs[0]:.1e},  |N_B + n g5 Pslash| = {errs[1]:.1e},  |N_C + n P'slash g5| = {errs[2]:.1e}")
    assert max(errs) < 1e-12

print("Step 2: integrals in d = 4 - 2 eps (n = -2 eps)")
eps, e, x, y, Dl, p2 = sp.symbols('epsilon e x y Delta p2', positive=True)
n = -2 * eps; d = 4 - 2 * eps
# int d^dl/(2pi)^d (l^2)^a/(l^2+Delta)^b
def tad(a, b):
    return sp.gamma(a + d / 2) * sp.gamma(b - a - d / 2) / ((4 * sp.pi) ** (d / 2) * sp.gamma(d / 2) * sp.gamma(b)) * Dl ** (d / 2 + a - b)
# J = int khat^2 /(k^2 (k+p)^2 (k+p')^2) = 2 int_simplex (n/d) int l^2/(l^2+Delta)^3 ; simplex area 1/2
J = sp.limit(sp.simplify((n / d) * tad(1, 3)), eps, 0)       # Delta-independent at eps=0; times 2*(1/2)
print("   J = int khat^2/(k^2 (k+p)^2 (k+p')^2) ->", J); assert sp.simplify(J + sp.Rational(1, 32) / sp.pi ** 2) == 0
# n * B0, B0 = int 1/(k^2 (k+p)^2) = int_0^1 dx tad(0,2)|_{Delta=x(1-x)p^2}; pole part 1/(16 pi^2 eps)
nB0 = sp.limit(sp.simplify(n * tad(0, 2)), eps, 0)
print("   n*B0 ->", nB0); assert sp.simplify(nB0 + sp.Rational(1, 8) / sp.pi ** 2) == 0
# int (pslash+kslash)/(k^2 (k+p)^2) = (pslash/2) B0  [k -> l - x p, int_0^1 (1-x) dx = 1/2]
g5q, g5p, g5pp = sp.symbols('g5q g5p g5pp')    # g5 qslash, g5 pslash, g5 p'slash  (q = p' - p, all 4-dim)
A = (-sp.I * e) ** 2 * (2 * sp.I) * (-sp.I) ** 2 * (-(2 - 0) * g5q) * J            # numerator -khat^2 (2-n) g5 q
B = (2 * sp.I * e) * (-sp.I * e) * (-sp.I) * (-1) * g5p * sp.Rational(1, 2) * nB0   # g5 ghat P ghat = -n g5 P ; int -> (p/2) B0
C = (-sp.I * e) * (2 * sp.I * e) * (-sp.I) * (-1) * (-g5pp) * sp.Rational(1, 2) * nB0  # ghat P' g5 ghat = -n P' g5 = +n g5 P'
tot = sp.simplify((A + B + C).subs({g5pp: g5p + g5q}))
print("   A =", sp.simplify(A), "  B =", sp.simplify(B), "  C =", sp.simplify(C))
print("   A+B+C =", tot)
alpha = e ** 2 / (4 * sp.pi)
assert sp.simplify(tot - (alpha / sp.pi) * sp.I * g5q) == 0
print("   = (alpha/pi) * i g5 qslash = (alpha/pi) x tree vertex of d_mu j5^mu   (tree: i (p-p')_mu gbar^mu g5 = i g5 qslash)")
print("   => bare WI d.j5 = Ohat is violated by a finite LOCAL term; restored by Z5 = 1 - alpha/pi.")
print("ALL Z5 CHECKS PASSED")
