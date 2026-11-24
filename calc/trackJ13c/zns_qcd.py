"""
J13c: non-singlet Z_5^ns, Z_MS^ns at two loops in QCD (n_f = 0), general covariant gauge, from the quark
vertex at q = 0 (Larin hep-ph/9302240 eq. recep), same extraction as calc/trackJ13/zns_proj.py:
    Z_2 [ Z_5 Z_MS Gamma_A(a0, eta0) - Gamma_V(a0, eta0) ] -> 0   (each scalar projection / its own tree)
    Z_2 = 1 - C_F (1 - eta) a/ep,  a0 = Z_a a,  Z_a = 1 - 11/3 C_A a/ep,  1 - eta0 = Z_3 (1 - eta),
    Z_3 = 1 + C_A (5/3 + eta/2) a/ep.
Graphs: classes N0 (tree), N1, N2 of runs.py (open line, J at every inner position).
Larin: Z_5^ns = 1 - 4 C_F a + a^2 (22 C_F^2 - 107/9 C_F C_A + ...), Z_MS^ns = 1 + a^2 22/3 C_F C_A/ep + ...
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runs  # noqa: E402
from combine import trunc  # noqa: E402

cF, cA, ep, eta, a = sp.symbols("cF cA ep eta a")
R = sp.Rational


def main():
    Za = 1 - R(11, 3) * cA * a / ep
    Z3 = 1 + cA * (R(5, 3) + eta / 2) * a / ep
    eta0 = eta - (Z3 - 1) * (1 - eta)
    Z2 = 1 - cF * (1 - eta) * a / ep
    for k in ("P1", "P2"):
        G = {}
        for o in ("A", "V"):
            tree = runs.total("N0", o + k)
            inv = sp.series(1 / tree, ep, 0, 6).removeO()
            num = Za * a * runs.total("N1", o + k).subs(eta, eta0) + a ** 2 * runs.total("N2", o + k)
            num = sp.expand(sp.series(sp.expand(num), a, 0, 3).removeO())
            G[o] = sp.expand(1 + num * inv)
        z1, z2, zp = sp.symbols("z1 z2 zp")
        X = sp.expand(sp.series(Z2 * ((1 + z1 * a + z2 * a ** 2) * (1 + zp * a ** 2 / ep) * G["A"] - G["V"]),
                                a, 0, 3).removeO())
        X1 = trunc(X.coeff(a, 1), 0)
        s1 = sp.solve(X1.coeff(ep, 0), z1)[0]
        X2 = trunc(X.coeff(a, 2).subs(z1, s1), 0)
        spp = sp.solve(X2.coeff(ep, -1), zp)[0]
        s2 = sp.solve(X2.coeff(ep, 0).subs(zp, spp), z2)[0]
        print("%s: a^1 pole %s ; a^2 double pole %s" % (k, sp.simplify(X1.coeff(ep, -1)),
                                                       sp.simplify(X2.coeff(ep, -2))))
        print("%s: Z_5^ns = 1 + (%s) a + (%s) a^2 ;  Z_MS^ns pole = (%s) a^2/ep" % (
            k, sp.factor(s1), sp.collect(sp.expand(s2), [cF, cA]), sp.factor(spp)))
    print("Larin (n_f = 0): Z_5^ns = 1 - 4 C_F a + (22 C_F^2 - 107/9 C_F C_A) a^2 ; Z_MS^ns = 1 + (22/3) C_F C_A a^2/ep")


if __name__ == "__main__":
    main()
