"""J13d: RG check of the two-loop double pole of Z_3 (note Sec. 3).

Z_3 = 1 + a z1/ep + a^2 (z22/ep^2 + z21/ep), Larin's xi (gluon propagator (g - xi qq/q^2)/q^2),
bare gauge parameter 1 - xi0 = Z_3 (1 - xi), da/dt = -ep a - beta0 a^2.
Finiteness of gamma_3 = d ln Z_3/dt at O(a^2) requires
    z22 = [z1^2 - beta0 z1 - z1 z1'(xi) (1 - xi)] / 2 ,
using dxi/dt = gamma_3 (1 - xi) with gamma_3 = -a z1 + O(a^2).
Compared with the computed double pole of combine.out / note Sec. 3.  n_f is Larin's (2 T_F n_f).
"""
import sympy as sp

cA, nf, xi = sp.symbols("cA nf xi")
z1 = cA * (sp.Rational(5, 3) + xi / 2) - sp.Rational(2, 3) * nf
beta0 = sp.Rational(11, 3) * cA - sp.Rational(2, 3) * nf
z22_rg = sp.expand((z1 ** 2 - beta0 * z1 - z1 * sp.diff(z1, xi) * (1 - xi)) / 2)
z22_computed = sp.expand(cA ** 2 * (-sp.Rational(25, 12) + sp.Rational(5, 24) * xi + xi ** 2 / 4)
                         + cA * nf * (sp.Rational(5, 6) - xi / 3))
print("z22 (RG)      =", sp.factor(z22_rg))
print("z22 (computed)=", sp.factor(z22_computed))
print("difference    =", sp.simplify(z22_rg - z22_computed))
