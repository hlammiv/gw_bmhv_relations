"""
J13d: assemble Larin's singlet chain (hep-ph/9302240 eqs. lhs, lhsres, rhsren, rhsres, two, z5s) in QCD
with every colour structure through a^2 (C_F^2, C_F C_A, C_A^2, C_F n_f, C_A n_f; Larin's n_f = 2 T_F n_f,
here T_F = 1/2), general covariant gauge (eta = Larin's xi), plus the gluon field renormalization Z_3
from our own two-loop self-energy and the quark-state check of the finite singlet constant.

  Z_3:   Z_3 * [1 - a0 S1(eta0)/(D-1) - a0^2 S2/(D-1)] finite   (S = transverse self-energy graph sums)
  lhs:   lhs_R/LO = Z_MS^s Z_3 Z_a [L1 + a0 L2(eta0) + a0^2 L3] / L1(0)
  rhs:   rhs_R/LO = Z_3 { Z_GG [R0 + a0 R1(eta0) + a0^2 R2] / R0(0) + (n_f/2) Z_GJ a0 [L1 + a0 L2] / L1(0) / a }
  a0 = Z_a a, Z_a = 1 - b0 a/ep + a^2 (b0^2/ep^2 - b1/(2 ep)), b0 = 11/3 C_A - 2/3 n_f,
  b1 = 34/3 C_A^2 - 2 C_F n_f - 10/3 C_A n_f;  Z_GG = Z_a (Larin's eq. restr; his eq. two);
  1 - eta0 = Z_3 (1 - eta).
Fitted to finiteness only: the a^2/ep coefficients of Z_MS^s (5 colour structures), the a/ep
coefficient of Z_GJ (C_F and C_A parts), the two-loop poles of Z_3.  Z_5^s = rhs/lhs at ep = 0.
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runs13d as R  # noqa: E402

cF, cA, ep, eta, a, nf = sp.symbols("cF cA ep eta a nf")
Rt = sp.Rational
z3 = sp.zeta(3)
D = 4 - 2 * ep


def trunc(e, n):
    e = sp.expand(e)
    if any(ep in d.free_symbols for d in [sp.denom(t) for t in sp.Add.make_args(e)]):
        e = sp.expand(sp.series(e, ep, 0, n + 1).removeO())
    return sp.Add(*[e.coeff(ep, k) * ep ** k for k in range(-6, n + 1)])


def clean(x):
    return sp.nsimplify(sp.expand(x), [z3, sp.pi ** 2])


def ser_a(x, n):
    x = sp.expand(x)
    return sp.Add(*[x.coeff(a, k) * a ** k for k in range(0, n + 1)])


def mult(*fs, n=2):
    out = 1
    for f in fs:
        out = ser_a(sp.expand(out * f), n)
    return out


def tot(cls, pn=None, filt=None):
    s, miss = R.total(cls, pn, filt)
    if miss:
        raise RuntimeError("%s: %d graphs missing" % (cls, miss))
    return s.subs(sp.Symbol("nf"), nf)


MONOS = {"C_F^2": cF ** 2, "C_F C_A": cF * cA, "C_A^2": cA ** 2, "C_F n_f": cF * nf, "C_A n_f": cA * nf}


def part(x, mono):
    x = sp.expand(x)
    p = sp.Poly(x, cF, cA, nf)
    m = sp.Poly(mono, cF, cA, nf).monoms()[0]
    return sp.expand(p.coeff_monomial(m))


LARIN_LHS2 = {"C_F^2": -6, "C_F C_A": Rt(323, 9) + 8 * eta - 2 * eta ** 2,
              "C_F n_f": Rt(-349, 18) + 8 * z3,
              "C_A n_f": Rt(-343, 24) - 12 * z3 + Rt(22, 9) * eta - Rt(5, 9) * eta ** 2,
              "C_A^2": Rt(4537, 48) + 4 * z3 + 3 * z3 * eta - Rt(1, 4) * z3 * eta ** 2 + Rt(2467, 288) * eta
              - Rt(131, 72) * eta ** 2 - Rt(7, 8) * eta ** 3 + Rt(3, 16) * eta ** 4}
LARIN_RHS2 = dict(LARIN_LHS2, **{"C_F^2": 0, "C_F C_A": 0, "C_F n_f": Rt(-53, 3) + 8 * z3})


def zthree(S1, S2):
    """two-loop Z_3 from finiteness of the transverse two-point function."""
    z11, z12, z22, z21 = sp.symbols("z11 z12 z22 z21")
    b0 = Rt(11, 3) * cA - Rt(2, 3) * nf
    Za = 1 - b0 * a / ep
    pole1 = sp.expand(trunc(S1 / (D - 1), 0).coeff(ep, -1))
    Z3 = 1 + a * pole1 / ep + a ** 2 * (z22 / ep ** 2 + z21 / ep)
    eta0 = 1 - (1 + a * pole1 / ep) * (1 - eta)
    X = 1 - a * Za * S1.subs(eta, eta0) / (D - 1) - a ** 2 * S2 / (D - 1)
    Y = sp.expand(mult(Z3, X, n=2))
    y1 = trunc(sp.expand(Y.coeff(a, 1)), 0)
    y2 = trunc(sp.expand(Y.coeff(a, 2)), 0)
    sol = sp.solve([y2.coeff(ep, -2), y2.coeff(ep, -1)], [z22, z21], dict=True)[0]
    return pole1, sol[z22], sol[z21], clean(y1.coeff(ep, -1)), sp.simplify(Z3.subs(sol))


def main():
    print("== gluon self-energy, Z_3")
    S1T, S1L = tot("SE1", "T"), tot("SE1", "L")
    S2T, S2L = tot("SE2", "T"), tot("SE2", "L")
    print("Q_mu Q_nu projection (must vanish): one loop", sp.simplify(S1L), "; two loops", sp.simplify(trunc(S2L, 0)))
    p1, z22, z21, chk, Z3 = zthree(S1T, S2T)
    print("Z_3 one loop a/ep:", sp.collect(sp.factor_terms(p1), [cA, nf]), " (expected C_A(5/3 + xi/2) - 2/3 n_f)")
    print("Z_3 two loops a^2/ep^2:", sp.collect(sp.expand(z22), [cA, nf]))
    print("Z_3 two loops a^2/ep  :", sp.collect(sp.expand(z21), [cA, cF, nf]))
    b0 = Rt(11, 3) * cA - Rt(2, 3) * nf
    g1 = p1      # gamma_3 one-loop coefficient (Z = 1 + g1 a/ep): RG predicts z22 = (g1^2 - b0 g1 + (dg1/deta)*... )/2
    # RG check of the double pole: d Z_3/d ln mu^2 finite; with da/dlnmu^2 = -ep a - b0 a^2, deta/dlnmu^2 = -gamma3 (1-eta)
    gam = -a * sp.diff(sp.expand(Z3.coeff(a, 1) * a), a)
    print("   (double-pole RG check below via lhs/rhs finiteness)")
    Z3 = sp.expand(Z3)

    print("== lhs and rhs")
    L1, L2 = tot("L1"), tot("L2")
    try:
        L3 = tot("L3")
        haveL3 = True
    except RuntimeError as e:
        print("L3 incomplete:", e, "-> lhs a^2 not assembled (set to 0)")
        L3, haveL3 = 0, False
    R0, R1, R2 = tot("R0"), tot("R1"), tot("R2")
    l0, r0 = L1.coeff(ep, 0), R0.coeff(ep, 0)
    print("LO: L1(0) =", l0, " R0(0) =", r0)
    b1 = Rt(34, 3) * cA ** 2 - 2 * cF * nf - Rt(10, 3) * cA * nf
    Za = 1 - b0 * a / ep + a ** 2 * (b0 ** 2 / ep ** 2 - b1 / (2 * ep))
    eta0 = sp.expand(1 - Z3 * (1 - eta))
    eta0 = ser_a(eta0, 1)
    zs = {k: sp.Symbol("zs_" + k.replace(" ", "").replace("^", "")) for k in MONOS}
    Zms = 1 + a ** 2 * sum(zs[k] * MONOS[k] for k in MONOS) / ep
    gF, gA = sp.symbols("gF gA")
    ZGJ = a * (gF * cF + gA * cA) / ep
    lhs = mult(Zms, Z3, Za, sp.expand(L1 + a * Za * L2.subs(eta, eta0) + a ** 2 * L3) / l0, n=2)
    rhs = mult(Z3, Za, sp.expand(R0 + a * Za * R1.subs(eta, eta0) + a ** 2 * R2) / r0, n=2) + \
        mult(Z3, nf / 2 * ZGJ * a * Za * (L1 + a * Za * L2) / l0, n=2)
    rhs = ser_a(sp.expand(rhs), 2)
    out = {}
    for name, X in (("lhs", lhs), ("rhs", rhs)):
        x1 = trunc(X.coeff(a, 1), 0)
        x2 = trunc(X.coeff(a, 2), 0)
        print(name, "a^1: poles", clean(x1.coeff(ep, -1)), "; finite", sp.collect(clean(x1.coeff(ep, 0)), [cF, cA, eta]))
        out[name] = {"a1": clean(x1.coeff(ep, 0)), "x2": x2}
    # fits
    sol = {}
    for k, m in MONOS.items():
        p2 = clean(part(out["lhs"]["x2"].coeff(ep, -2), m))
        p1_ = part(out["lhs"]["x2"].coeff(ep, -1), m)
        s = sp.solve(p1_, zs[k])
        sol[zs[k]] = s[0] if s else None
        print("lhs a^2 %-8s 1/ep^2 = %s ; Z_MS^s pole fitted: %s" % (k, p2, s))
    rsol = {}
    for k, m in MONOS.items():
        p2 = clean(part(out["rhs"]["x2"].coeff(ep, -2), m))
        p1_ = clean(part(out["rhs"]["x2"].coeff(ep, -1), m))
        print("rhs a^2 %-8s 1/ep^2 = %s ; 1/ep = %s" % (k, p2, sp.collect(p1_, [gF, gA])))
    s = sp.solve([clean(part(out["rhs"]["x2"].coeff(ep, -1), cF * nf))], [gF], dict=True)
    rsol[gF] = s[0][gF] if s else 0
    sA = sp.solve([clean(part(out["rhs"]["x2"].coeff(ep, -1), cA * nf))], [gA], dict=True)
    print("Z_GJ fit: C_F part", rsol[gF], " (Larin 12);  C_A part from the C_A n_f pole:", sA,
          " (Larin 0; = 0 is the test of Z_3^(2), Z_GG = Z_a at C_A n_f)")
    rsol[gA] = 0
    fin = {}
    for name in ("lhs", "rhs"):
        x2 = out[name]["x2"].subs(sol if name == "lhs" else rsol)
        fin[name] = {}
        for k, m in MONOS.items():
            c = part(x2, m)
            fin[name][k] = (clean(c.coeff(ep, -1)), clean(c.coeff(ep, 0)))
    print("== finite parts at a^2 (normalized to LO), Q^2 = mu^2")
    for k in MONOS:
        for name, lar in (("lhs", LARIN_LHS2), ("rhs", LARIN_RHS2)):
            pole, f = fin[name][k]
            print("%s %-8s pole %s ; finite %s ; Larin %s ; diff %s" % (
                name, k, pole, sp.collect(f, eta), lar[k], sp.simplify(f - lar[k])))
    # Z_5^s
    lf = 1 + a * out["lhs"]["a1"] + a ** 2 * sum(fin["lhs"][k][1] * MONOS[k] for k in MONOS)
    rf = 1 + a * out["rhs"]["a1"] + a ** 2 * sum(fin["rhs"][k][1] * MONOS[k] for k in MONOS)
    Z5 = sp.expand(sp.series(rf / lf, a, 0, 3).removeO())
    print("Z_5^s a^1:", sp.collect(clean(Z5.coeff(a, 1)), [cF, cA]))
    for k, m in MONOS.items():
        print("Z_5^s a^2 %-8s %s" % (k, sp.simplify(clean(part(Z5.coeff(a, 2), m)))))
    print("   Larin eq. z5s: 1 - 4 C_F a + a^2 (22 C_F^2 - 107/9 C_A C_F + 31/18 C_F n_f)")
    print("Z_MS^s a^2/ep:", {k: sol[zs[k]] for k in MONOS}, "  Larin: C_F C_A 22/3, C_F n_f 5/3, others 0")

    # quark states
    print("== quark states: (Z^s - Z^ns) at a^2 from the anomalous Ward identity")
    kap2 = l0 / r0     # c_K / c_J (LO anomaly with the T_F of the lhs colour normalization)
    for pn in ("P1", "P2"):
        QT, PS, KQ = tot("QT", pn), tot("PS", pn), tot("KQ", pn)
        t = QT
        ps = sp.expand(sp.series(PS / t, ep, 0, 1).removeO())
        kq = sp.expand(sp.series(KQ / t, ep, 0, 1).removeO())
        print(pn, ": tree", sp.factor(t), "; PS/tree", sp.collect(trunc(ps, 0), ep), "; KQ/tree (K units)",
              sp.collect(trunc(kq, 0), ep))
        delta = trunc(sp.expand(-ps + nf / 2 * (kap2 * kq + 12 * cF / ep)), 0)
        print("   delta = -PS + (n_f/2)(kappa KQ + 12 C_F/ep):", sp.collect(clean(delta), ep),
              " ; Larin: Z5^s Z_MS^s - Z5^ns Z_MS^ns = C_F n_f (3/ep + 3/2)")


if __name__ == "__main__":
    main()
