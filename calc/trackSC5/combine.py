"""SC5 item (1): assemble the singlet chain from the cached FORM/Forcer results of singlet.py.

lhs/LO = Z_MS^s Z_3 Z_a [l1 + a Z_a l2(xi_0) + a^2 Z_a^2 l3] / l1(ep = 0)
rhs/LO = Z_3 Z_a [r0 + a r1(xi_0)] / r0(ep = 0)            (Z_GGt = Z_a, Larin's ansatz, used at one loop only)
Z_3 = 1 + C_A (5/3 + xi/2) a/ep  (checked here from the self-energy), Z_a = 1 - 11/3 C_A a/ep, 1 - xi_0 = Z_3 (1 - xi).
Only the C_F^2 and C_F C_A parts of l3 are computed (graphs with >= 4 quark-gluon vertices on the J5 loop);
Z_MS^s is fitted (poles), Z_5^s = rhs/lhs at ep -> 0.
usage: python3 -I combine.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import singlet as S

ep, eta, CF, CA, a = S.ep, S.eta, S.CF, S.CA, sp.Symbol("a")
z3 = S.Z["z3"]


def total(cls, which=None):
    jobs = S.plan(cls)[0]
    tot = 0
    for jb in jobs:
        if not jb["need"]:
            continue
        num, den, vxs, idxs = S.lorentz(jb["m"], cls, jb["ch"])
        kind, nq, n3, ngh, n4, nK, loops, depth = S.CLASSES[cls]
        tag = jb["tag"] + (which if kind == "se" else "")
        if not os.path.exists(os.path.join(S.RES, tag + ".json")):
            raise FileNotFoundError(tag)
        if kind == "se":
            v = S.form_run(jb["tag"] + which, num, den, vxs, idxs, loops, depth)
        else:
            v = S.form_run(jb["tag"], num, den, vxs, idxs, loops, depth)
        col = sum(c * mm for mm, c in jb["col"].items())
        tot += jb["w"].numerator * sp.Rational(1, jb["w"].denominator) * col * v
    return sp.expand(tot)


def series_part(x, k):
    return sp.expand(x).coeff(ep, k)


def main():
    print("== checks of the rules")
    SEdd = total("SE3", "dd") + total("SEH", "dd")
    SEQQ = total("SE3", "QQ") + total("SEH", "QQ")
    print("gluon self-energy: Q Q projection =", sp.simplify(SEQQ), "; delta projection pole/(D-1) =",
          sp.factor(series_part(SEdd, -1) / 3), "  [Z_3 C_A part: 5/3 + xi/2]")
    l1 = total("L1"); r0 = total("R0")
    L10, R00 = l1.subs(ep, 0), r0.subs(ep, 0)
    print("LO: l1 =", sp.factor(l1.subs(ep, 0)), "(1 + ...),  l1/l1(0) =", sp.expand(l1 / L10), "; r0 =", sp.factor(r0))
    l2 = sp.expand(sum(total(c) for c in ("L2a", "L2b", "L2c")))
    r1 = sp.expand(total("R1a") + total("R1b"))
    # per-class two-loop/one-loop info
    for c in ("L2a", "L2b", "L2c", "R1a", "R1b"):
        t = total(c); N0 = L10 if c[0] == "L" else R00
        print("   %s: poles %s, finite %s" % (c, sp.factor(series_part(t, -1) / N0), sp.factor(series_part(t, 0) / N0)))
    try:
        l3 = sp.expand(sum(total(c) for c in ("L3a", "L3b", "L3c", "L3d")))
    except FileNotFoundError as e:
        print("three-loop results incomplete (missing %s): l3 set to 0, a^2 output meaningless" % e)
        l3 = 0
    Z3 = 1 + CA * (sp.Rational(5, 3) + eta / 2) * a / ep
    Za = 1 - sp.Rational(11, 3) * CA * a / ep
    eta0 = 1 - Z3 * (1 - eta)
    u = sp.symbols("u1:3"); v = sp.symbols("v1:5")
    ZMS = 1 + a * (u[0] * CF + u[1] * CA) / ep + a ** 2 * ((v[0] * CF ** 2 + v[1] * CF * CA) / ep + (v[2] * CF ** 2 + v[3] * CF * CA) / ep ** 2)
    l2_0 = l2.subs(eta, eta0)
    lhs = ZMS * Z3 * Za * (l1 + a * Za * l2_0 + a ** 2 * Za ** 2 * l3) / L10
    rhs = Z3 * Za * (r0 + a * r1.subs(eta, eta0)) / R00
    lhs = sp.expand(sp.series(sp.expand(lhs), a, 0, 3).removeO())
    rhs = sp.expand(sp.series(sp.expand(rhs), a, 0, 2).removeO())
    # O(a): poles must vanish
    L1c = lhs.coeff(a, 1); R1c = rhs.coeff(a, 1)
    sol1 = sp.solve([sp.expand(L1c).coeff(ep, -1).coeff(CF), sp.expand(L1c).coeff(ep, -1).coeff(CA)], u, dict=True)[0]
    print("lhs a^1: Z_MS^s(1) =", sol1, "; remaining poles", [sp.simplify(sp.expand(L1c.subs(sol1)).coeff(ep, k)) for k in (-2, -1)])
    X_l = sp.expand(L1c.subs(sol1).coeff(ep, 0))
    print("lhs a^1 finite:", sp.collect(X_l, [CF, CA]), "   Larin: 4 C_F + C_A (6 + 2 xi - xi^2/2)")
    print("rhs a^1 poles:", [sp.simplify(sp.expand(R1c).coeff(ep, k)) for k in (-2, -1)], "; finite:",
          sp.collect(sp.expand(R1c.coeff(ep, 0)), CA), "   Larin: C_A (6 + 2 xi - xi^2/2)")
    L2c = sp.expand(lhs.coeff(a, 2).subs(sol1))
    eqs = []
    for mm in (CF ** 2, CF * CA):
        for k in (-3, -2, -1):
            e = sp.expand(L2c.coeff(ep, k))
            e = sp.Poly(e, CF, CA).coeff_monomial(mm)
            eqs.append(e)
    sol2 = sp.solve([e for e in eqs if e != 0], v, dict=True)
    print("lhs a^2 pole equations solved:", sol2)
    sol2 = sol2[0]
    for mm, nmz in ((CF ** 2, "C_F^2"), (CF * CA, "C_F C_A")):
        rem = [sp.simplify(sp.Poly(sp.expand(L2c.subs(sol2).coeff(ep, k)), CF, CA).coeff_monomial(mm)) for k in (-3, -2, -1)]
        fin = sp.nsimplify(sp.simplify(sp.Poly(sp.expand(L2c.subs(sol2).coeff(ep, 0)), CF, CA).coeff_monomial(mm)))
        print("lhs a^2 %s: remaining poles %s ; finite = %s" % (nmz, rem, sp.expand(fin)))
    print("   Larin: C_F^2: -6, C_F C_A: 323/9 + 8 xi - 2 xi^2 ; Z_MS^s: C_F^2 0, C_F C_A 22/3 a^2/ep, no 1/ep^2")
    # Z_5^s
    lhsF = sp.expand(lhs.subs(sol1).subs(sol2)); rhsF = rhs
    l_1 = lhsF.coeff(a, 1).coeff(ep, 0); l_2 = lhsF.coeff(a, 2).coeff(ep, 0); r_1 = rhsF.coeff(a, 1).coeff(ep, 0)
    z1 = sp.expand(r_1 - l_1)
    z2 = sp.expand(-l_2 - z1 * l_1)                  # Z5 (1 + l1 a + l2 a^2) = 1 + r1 a (+ C_A^2 terms)
    print("Z_5^s: a^1 =", sp.collect(z1, [CF, CA]))
    for mm, nmz in ((CF ** 2, "C_F^2"), (CF * CA, "C_F C_A")):
        c = sp.nsimplify(sp.simplify(sp.Poly(z2, CF, CA).coeff_monomial(mm)))
        print("Z_5^s: a^2 %s = %s  (xi-free: %s)" % (nmz, c, not sp.simplify(c).has(eta)))
    print("   Larin z5s: 1 - 4 C_F a + a^2 (22 C_F^2 - 107/9 C_F C_A + ...)")
    print("== bare three-loop C_F C_A by class (normalized to l1(0)), poles and finite at xi = 0, 1")
    for c in ("L3a", "L3b", "L3c", "L3d"):
        t = sp.expand(total(c) / L10)
        P = lambda k: sp.Poly(sp.expand(t.coeff(ep, k)), CF, CA).coeff_monomial(CF * CA)
        print("   %s %s: 1/ep^2 %s, 1/ep %s ; finite xi=0: %s ; xi=1: %s" % (c, S.CLASSES[c][1:5], sp.factor(P(-2)), sp.factor(P(-1)),
              sp.nsimplify(sp.expand(P(0).subs(eta, 0))), sp.nsimplify(sp.expand(P(0).subs(eta, 1)))))


if __name__ == "__main__":
    main()
