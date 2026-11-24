"""
Track M6 (b1): the O(q) term of F at three loops, from Bose symmetry + dimensional analysis.

F(p1^2, p3^2, q^2) (q.Gamma = F eps^{mu1 mu3 p1 p3}) is symmetric under p1 <-> p3.  With q at leg 2,
p1 = p, p3 = -p-q; through O(q) only the hard region contributes (soft regions start at q^(2-2j eps),
regions3.out), so F = F0(p^2) + c(p^2) p.q + O(q^2, q^(2-2j eps)).  Symmetry p -> -p-q
(p^2 -> p^2 + 2 p.q + q^2, p.q -> -p.q - q^2) gives c = dF0/dp^2 exactly in eps.  For
F0 = sum_j X_j (-p^2)^(-j eps) (Minkowski, -p^2 = 1): c = eps * sum_j j X_j.
Checks: (i) M5 one-loop rows at O(eps) (calc/trackM5/assemble.out: T: 4/3 + eps(26/9 + 4/3 pq + ...),
KIN: -4 + eps(-10 - 4 pq + ...)) -> c = eps*K0 at L = 1;  (ii) three loops, F9 pieces
(trackM_structures.tex): c at eps^0 per row and in total.
"""
import sympy as sp
ep, xi, z3 = sp.symbols('ep xi zeta3')

# (i) one loop: X_1 = K0 (eps^0 part) -> c at O(eps) = 1*K0
for name, K0, c_m5 in (("triangle T", sp.Rational(4, 3), sp.Rational(4, 3)), ("kinetic KIN", -4, -4)):
    print("one loop %-12s predicted O(eps) pq coefficient %s, M5 assemble.out %s, agree %s"
          % (name, K0, c_m5, K0 == c_m5))

# (ii) three loops: X_j with scaling (-k^2)^(-j eps); only poles matter for c at eps^0
rows = {
    "TrY7": {3: -xi*(xi + 3)/(6*ep) - sp.Rational(449, 180) + xi*(sp.Rational(24, 35)*z3 - sp.Rational(6577, 945)) - sp.Rational(263, 540)*xi**2,
             2: xi*(xi + 3)/(3*ep) - sp.Rational(265, 18) + xi*(sp.Rational(67127, 7560) - sp.Rational(24, 35)*z3) + sp.Rational(607, 1080)*xi**2,
             1: -xi*(xi + 3)/(6*ep) + sp.Rational(1033, 60) - sp.Rational(691, 360)*xi - sp.Rational(3, 40)*xi**2},
    "TrY5TrY2": {3: -(3*xi**2 + 4*xi + 153)/(180*ep) - sp.Rational(6652771, 680400) + sp.Rational(272, 35)*z3 - sp.Rational(6077, 48600)*xi + sp.Rational(4847, 97200)*xi**2,
                 2: (3*xi**2 + 4*xi + 153)/(90*ep) + sp.Rational(1022573, 85050) - sp.Rational(272, 35)*z3 + sp.Rational(9443, 48600)*xi - sp.Rational(6919, 48600)*xi**2,
                 1: -(3*xi**2 + 4*xi + 153)/(180*ep) - sp.Rational(24251, 10800) - sp.Rational(187, 2700)*xi + sp.Rational(37, 400)*xi**2},
}
for s, X in rows.items():
    tot0 = sp.simplify(sum(X.values()))
    print("\n%s: K3 = sum X_j = %s (F9)" % (s, tot0))
    ctot = 0
    for j, Xj in X.items():
        cj = sp.limit(sp.expand(ep*j*Xj), ep, 0)
        ctot += cj
        print("   row X_%d: c (coefficient of p.q in F at eps^0) = %s" % (j, sp.factor(cj)))
    print("   total c at eps^0 = %s" % sp.simplify(ctot))
