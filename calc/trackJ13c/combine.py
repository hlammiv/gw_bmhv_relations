"""
J13c: assemble Larin's gluon-state chain (hep-ph/9302240 eqs. lhs, lhsres, rhsres, two, z5s) in QCD,
n_f-independent part, general covariant gauge (eta = Larin's xi; propagator (g - xi qq/q^2)/q^2).

  lhs_R / (a L1(0)) = Z_MS^s Z_3 Z_a [L1 + a Z_a L2(eta_0) + a^2 Z_a^2 L3] / L1(0)
  rhs_R / R0(0)     = Z_3 Z_GG~ [R0 + a R1(eta_0)] / R0(0)        (Z_GG~ = Z_a at one loop, Larin eq. two)
  Z_3 = 1 + a/ep C_A (5/3 + eta/2)       (one-loop gluon field, checked by SE1 below)
  Z_a = 1 - 11/3 C_A a/ep + a^2 C_A^2 (121/9/ep^2 - 17/3/ep)     (n_f = 0)
  1 - eta_0 = Z_3 (1 - eta)
L3 contains every three-loop graph with a C_F^2 or C_F C_A colour coefficient (all have >= 4 quark-gluon
vertices on the J5 loop); its C_A^2 part is incomplete and is not used.  Z_MS^s at a^2: the C_F C_A and
C_F^2 pole coefficients are fitted to finiteness (the only fits).  Z_5^s = rhs/lhs (Larin eq. z5s).
The rhs has no C_F C_A or C_F^2 term at a^2 (C_F needs a quark loop -> n_f), so Z_5^s|_{C_F C_A, C_F^2}
needs only R1 from the rhs.
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runs  # noqa: E402

cF, cA, ep, eta, a = sp.symbols("cF cA ep eta a")
R = sp.Rational


def trunc(e, n):
    e = sp.expand(e)
    return sp.Add(*[e.coeff(ep, k) * ep ** k for k in range(-4, n + 1)])


def clean(x):
    return sp.nsimplify(sp.expand(x), [sp.zeta(3), sp.pi ** 2])


def main():
    T = {c: runs.total(c) for c in ("L1", "L2", "L3", "R0", "R1")}
    se_T, se_L = runs.total("SE1", "T"), runs.total("SE1", "L")
    print("== checks")
    print("gluon self-energy (one loop): Q_mu Q_nu projection =", sp.simplify(se_L),
          "; delta projection pole/(D-1) =", sp.factor(se_T.coeff(ep, -1) / 3),
          " (Z_3 C_A part (5/3 + eta/2))")
    L1, L2, L3, R0, R1 = (T[c] for c in ("L1", "L2", "L3", "R0", "R1"))
    l0, r0 = L1.coeff(ep, 0), R0.coeff(ep, 0)
    print("LO: L1(0) =", l0, " R0(0) =", r0)
    Z3 = 1 + a / ep * cA * (R(5, 3) + eta / 2)
    Za = 1 - R(11, 3) * cA * a / ep + a ** 2 * cA ** 2 * (R(121, 9) / ep ** 2 - R(17, 3) / ep)
    eta0 = eta - (Z3 - 1) * (1 - eta)
    zFA, zFF, zAA = sp.symbols("zFA zFF zAA")
    Zms = 1 + a ** 2 * (zFA * cF * cA + zFF * cF ** 2 + zAA * cA ** 2) / ep
    L2b = L2.subs(eta, eta0)
    lhs = sp.expand(Zms * Z3 * Za * (L1 + a * Za * L2b + a ** 2 * Za ** 2 * L3) / l0)
    rhs = sp.expand(Z3 * Za * (R0 + a * R1.subs(eta, eta0)) / r0)
    lhs = sp.expand(sp.series(lhs, a, 0, 3).removeO())
    rhs = sp.expand(sp.series(rhs, a, 0, 2).removeO())
    out = {}
    for k in (0, 1, 2):
        out[k] = trunc(lhs.coeff(a, k), 0)
    print("lhs a^0:", clean(out[0].coeff(ep, 0)))
    l1 = out[1]
    print("lhs a^1 poles:", clean(l1.coeff(ep, -1)), "; finite:", sp.collect(clean(l1.coeff(ep, 0)), [cF, cA]),
          "  Larin: 4 C_F + C_A (6 + 2 xi - xi^2/2)")
    r1 = trunc(rhs.coeff(a, 1), 0)
    print("rhs a^1 poles:", clean(r1.coeff(ep, -1)), "; finite:", sp.collect(clean(r1.coeff(ep, 0)), [cA]),
          "  Larin: C_A (6 + 2 xi - xi^2/2)")
    l2 = out[2]
    res = {}
    for name, mono, z in (("C_F^2", cF ** 2, zFF), ("C_F C_A", cF * cA, zFA)):
        full = sp.expand(sp.expand(l2).coeff(cF, sp.degree(mono, cF)).coeff(cA, sp.degree(mono, cA)))
        p1 = sp.expand(full.coeff(ep, -1))
        sol = sp.solve(p1, z)
        fin = clean(full.coeff(ep, 0).subs(z, sol[0] if sol else 0))
        res[name] = (sol, fin)
        print("lhs a^2 %s: 1/ep^2 = %s ; Z_MS^s pole (a^2/ep) = %s ; finite = %s" % (
            name, clean(full.coeff(ep, -2)), sol, sp.collect(fin, eta)))
    print("   Larin: C_F^2: -6 (Z_MS^s: no C_F^2 term);  C_F C_A: 323/9 + 8 xi - 2 xi^2 (Z_MS^s: 22/3)")
    # Z_5^s = rhs/lhs through a^2, C_F^2 and C_F C_A parts
    X = sp.Symbol("X")
    lhsF = 1 + a * clean(l1.coeff(ep, 0)) + a ** 2 * (res["C_F^2"][1] * cF ** 2 + res["C_F C_A"][1] * cF * cA)
    rhsF = 1 + a * clean(r1.coeff(ep, 0))
    Z5 = sp.expand(sp.series(rhsF / lhsF, a, 0, 3).removeO())
    z1 = sp.collect(Z5.coeff(a, 1), [cF, cA])
    z2 = sp.expand(Z5.coeff(a, 2))
    print("Z_5^s: a^1:", z1, "; a^2 C_F^2:", clean(z2.coeff(cF, 2)), "; a^2 C_F C_A:",
          clean(z2.coeff(cF, 1).coeff(cA, 1)), " (eta-independent:", not clean(z2.coeff(cF, 1).coeff(cA, 1)).has(eta), ")")
    print("   Larin eq. z5s: 1 - 4 C_F a + a^2 (22 C_F^2 - 107/9 C_A C_F + 31/18 C_F n_f)")
    # class split of the C_F C_A three-loop graphs (bare, Feynman and Landau)
    print("== bare three-loop C_F C_A by vertex class, normalized to L1(0) (finite parts at eta = 0, 1)")
    gs = runs.graphs("L3")
    byspec = {}
    for i, g in enumerate(gs):
        v = runs.Q.run(g, "L3_%03d" % i, runs.DEPTH["L3"], 2)
        byspec[tuple(g["spec"][1:5])] = byspec.get(tuple(g["spec"][1:5]), 0) + v
    for k, v in byspec.items():
        c = sp.expand(sp.expand(v).coeff(cF, 1).coeff(cA, 1) / l0)
        print("  (n_q, n_3g, n_gh, n_4g) =", k, ": poles", [clean(trunc(c, 0).coeff(ep, j)) for j in (-2, -1)],
              "; finite xi=0:", clean(trunc(c, 0).coeff(ep, 0).subs(eta, 0)), " xi=1:",
              clean(trunc(c, 0).coeff(ep, 0).subs(eta, 1)))


if __name__ == "__main__":
    main()
