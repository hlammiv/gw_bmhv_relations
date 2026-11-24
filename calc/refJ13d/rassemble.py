"""Referee J13d: assemble the n_f sector of Larin's singlet chain from the referee's own graphs.
usage: python3 -I rassemble.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rgen as R
import rjobs as J
import sympy as sp

ep, eta, nf, CF, CA = R.ep, R.eta, R.nf, R.CF, R.CA
z2, z3 = R.z2, R.z3
a = sp.Symbol("a")
MISSING = []


def total(setname, proj=None, bycls=False):
    tot, cls = 0, {}
    for j in J.joblist(setname):
        if j["col"] == 0:
            continue
        tag = j["tag"] + ("" if proj is None else "_" + proj)
        if not os.path.exists(os.path.join(R.FW, tag + ".json")):
            MISSING.append(tag)
            continue
        v = R.form(tag, None, None, None, None, None)  # cached
        x = sp.expand(j["w"] * j["col"] * v * nf ** j["nY"])
        tot += x
        cls[j["cls"]] = cls.get(j["cls"], 0) + x
    return (sp.expand(tot), cls) if bycls else sp.expand(tot)


def ser(x, n):
    return sp.expand(sp.series(sp.expand(x), ep, 0, n + 1).removeO())


def coeffs(x, monos):
    x = sp.expand(x)
    out = {}
    for m in monos:
        c = x
        for s, p in zip((CF, CA, nf), m):
            c = c.coeff(s, p)
        out[m] = sp.expand(c)
    return out


def ghost_SE():
    """one-loop ghost loop, colour factored: -C_A * int r_al r'_be / (r^2 r'^2); r out of V1 along ghost arrow.
    V1 (al, Q in): line r V1->V2, line s V2->V1: vx(Q, -r, s); V2: vx(-Q, r, -s).
    V = -i f^{cbar, glue, c} p_out ; loop (-1);  colour f^{x e1 y} f^{y e2 x} = -C_A.
    kinematic: (-1) * (-i r_al)(-i s_be) = +r_al s_be  -> total -C_A r_al s_be"""
    out = {}
    for pn, pj in (("dd", "d_(mu1,mu2)"), ("QQ", "Q(mu1)*Q(mu2)")):
        v = R.form("SEgh_" + pn, "r(mu1)*s(mu2)*" + pj, [("r", 1), ("s", 1)], ["vx(Q,-r,s)", "vx(-Q,r,-s)"],
                   ["mu1", "mu2"], 0)
        out[pn] = sp.expand(-CA * v)
    return out


def main():
    D = 4 - 2 * ep
    # ---------------- gluon self-energy
    gh = ghost_SE()
    s1dd = total("SE1", "dd") + gh["dd"]
    s1QQ = total("SE1", "QQ") + gh["QQ"]
    s2dd = total("SE2nf", "dd")
    s2QQ = total("SE2nf", "QQ")
    print("== gluon self-energy")
    print("QQ projection one loop:", sp.simplify(s1QQ), "; two loops (n_f graphs):", sp.simplify(ser(s2QQ, 0)))
    s1 = ser(s1dd / (D - 1), 2)
    s2 = ser(s2dd / (D - 1), 1)
    print("Pi_T one-loop pole:", sp.factor(s1.coeff(ep, -1)))
    # Z_3 from Z_3 (1 - a0 s1(xi0) - a0^2 s2) finite
    b0 = sp.Rational(11, 3) * CA - sp.Rational(2, 3) * nf
    b1 = sp.Rational(34, 3) * CA ** 2 - 2 * CF * nf - sp.Rational(10, 3) * CA * nf
    Za = 1 - b0 * a / ep + a ** 2 * (b0 ** 2 / ep ** 2 - b1 / (2 * ep))
    x11, x21, x22 = sp.symbols("x11 x21 x22")
    # z31 from one loop
    z31 = sp.expand(s1.coeff(ep, -1))
    Z3a = 1 + a * z31 / ep

    def xi0(Z3):
        return 1 - Z3 * (1 - eta)

    def sub_xi(expr, Z3, order):
        # expr(eta) -> expr(xi0) expanded to the given order in a
        x0 = sp.expand(xi0(Z3))
        d = sp.expand(x0 - eta)
        out, term = 0, expr
        for k in range(order + 1):
            out += term * d ** k / sp.factorial(k)
            term = sp.diff(term, eta)
        return sp.expand(out)

    unk = sp.symbols("u1:12")
    z32 = sum(u * m for u, m in zip(unk[:5], [CA * nf / ep ** 2, CF * nf / ep ** 2, CA * nf / ep, CF * nf / ep,
                                                    sp.Integer(0)]))
    Z3 = 1 + a * z31 / ep + a ** 2 * z32
    a0 = a * Za
    Pi = sp.expand(a0 * sub_xi(s1, Z3, 1) + a0 ** 2 * s2)
    E = sp.expand(Z3 * (1 - Pi))
    E2 = sp.expand(sp.series(E, a, 0, 3).removeO().coeff(a, 2))
    E2 = ser(E2, 0)
    eqs = []
    for m in ((0, 1, 1), (1, 0, 1)):
        c = coeffs(E2, [m])[m]
        eqs += [c.coeff(ep, -2), c.coeff(ep, -1)]
    sol = sp.solve(eqs, unk[:4], dict=True)[0]
    Z3 = sp.expand(Z3.subs(sol).subs(unk[4], 0))
    z32nf = sp.expand(Z3.coeff(a, 2))
    print("Z_3 one loop a/ep:", sp.factor(z31))
    print("Z_3 two loops, n_f part:", sp.collect(z32nf, [CA, CF, ep], sp.factor))
    print("   (Pi_T C_F n_f two-loop pole check: residual",
          [sp.simplify(coeffs(E2.subs(sol), [m])[m].coeff(ep, k)) for m in ((0, 1, 1), (1, 0, 1)) for k in (-2, -1)], ")")
    # RG prediction of the double pole (n_f part): z22 = (1/2) z1 (z1 + b0) - ... check: d/dlnmu of Z3
    # gamma_3 = -a d z31... we check instead: finiteness of gamma_3 implies z32^(2) = (1/2)[z31^2 + b0 z31 + (1-eta)...]
    zz = sp.symbols("zz")
    # generic: Z = 1 + a z1(eta)/ep + a^2 z2/ep^2..., da/dt = -ep a - b0 a^2, d(1-eta)/dt = -gamma (1-eta),
    # gamma = dlnZ/dt (t = ln mu^2); finiteness at a^2: 2 z22 = z1^2 + b0 z1 - (1-eta) z1 dz1/deta ... (sign of eta)
    z1 = z31
    pred = sp.expand(sp.Rational(1, 2) * (z1 ** 2 + b0 * z1 + (-(1 - eta)) * (-z1) * sp.diff(z1, eta) * (-1)))
    # (derived below numerically rather than trusted): print both
    dbl = sp.expand(z32nf.coeff(ep, -2))
    print("   double pole computed (n_f part):", sp.factor(dbl))

    # ---------------- lhs
    l1 = total("L1")
    Lo = sp.expand(ser(l1, 3).coeff(ep, 0))
    print("== lhs; L1(0) =", Lo)
    l1n = ser(l1 / Lo, 2)
    l2, l2c = total("L2", bycls=True)
    l2n = ser(l2 / Lo, 1)
    l3, l3c = total("L3nf", bycls=True)
    l3n = ser(l3 / Lo, 0)
    print("L1/L1(0) =", l1n)
    print("L2/L1(0): poles", [sp.factor(l2n.coeff(ep, k)) for k in (-2, -1)], "finite", sp.factor(l2n.coeff(ep, 0)))
    for k, v in l3c.items():
        vv = ser(v / Lo, 0)
        print("  bare L3 class %-8s" % k, [sp.factor(vv.coeff(ep, i).subs(eta, 0)) for i in (-3, -2, -1, 0)],
              " eta-degree", sp.degree(sp.expand(vv), eta) if vv != 0 else 0)
    ym = sp.symbols("y1:9")
    Zms = 1 + a * (ym[0] * CF + ym[1] * CA) / ep + a ** 2 * (ym[2] * CF * nf / ep + ym[3] * CA * nf / ep +
                                                            ym[4] * CF * nf / ep ** 2 + ym[5] * CA * nf / ep ** 2)
    X = l1n + a0 * sub_xi(l2n, Z3, 1) + a0 ** 2 * l3n
    lhs = sp.expand(sp.series(sp.expand(Zms * Z3 * Za * X), a, 0, 3).removeO())
    lhs1 = ser(lhs.coeff(a, 1), 0)
    s1sol = sp.solve([lhs1.coeff(ep, -1).coeff(CF), lhs1.coeff(ep, -1).coeff(CA)], ym[:2], dict=True)[0]
    print("lhs a^1: Z_MS^s a/ep fitted", s1sol, " finite:", sp.collect(sp.expand(lhs1.coeff(ep, 0).subs(s1sol)), [CF, CA], sp.factor))
    lhs2 = ser(lhs.coeff(a, 2).subs(s1sol), 0)
    res = {}
    for nm, m, yd, ys in (("C_F n_f", (1, 0, 1), ym[4], ym[2]), ("C_A n_f", (0, 1, 1), ym[5], ym[3])):
        c = coeffs(lhs2, [m])[m]
        c3 = c.coeff(ep, -3)
        sd = sp.solve(c.coeff(ep, -2), yd)
        c = c.subs(yd, sd[0])
        ss = sp.solve(c.coeff(ep, -1), ys)
        fin = sp.expand(c.subs(ys, ss[0]).coeff(ep, 0))
        res[nm] = fin
        print("lhs a^2 %s: 1/ep^3 %s ; Z_MS^s 1/ep^2 fitted %s ; Z_MS^s 1/ep fitted %s (as function of xi) ; finite %s"
              % (nm, c3, sp.factor(sd[0]), sp.factor(ss[0]), sp.collect(fin, eta)))
    lar = {"C_F n_f": -sp.Rational(349, 18) + 8 * z3,
           "C_A n_f": -sp.Rational(343, 24) - 12 * z3 + sp.Rational(22, 9) * eta - sp.Rational(5, 9) * eta ** 2}
    for k in res:
        print("   Larin lhs %s: %s ; diff %s" % (k, lar[k], sp.simplify(res[k] - lar[k])))

    # ---------------- rhs
    r0 = total("R0")
    Ro = sp.expand(ser(r0, 2).coeff(ep, 0))
    print("== rhs; R0 =", sp.factor(r0))
    r0n = ser(r0 / Ro, 2)
    r1 = total("R1")
    r1n = ser(r1 / Ro, 1)
    r2, r2c = total("R2nf", bycls=True)
    r2n = ser(r2 / Ro, 0)
    print("R1/R0: poles", [sp.factor(r1n.coeff(ep, k)) for k in (-2, -1)], "finite", sp.factor(r1n.coeff(ep, 0)))
    for k, v in r2c.items():
        vv = ser(v / Ro, 0)
        print("  bare R2 class %-8s" % k, [sp.factor(vv.coeff(ep, i).subs(eta, 0)) for i in (-2, -1, 0)])
    gF, gA = sp.symbols("gF gA")
    ZGJ = a * (gF * CF + gA * CA) / ep
    Y = r0n + a0 * sub_xi(r1n, Z3, 1) + a0 ** 2 * r2n
    rhs = sp.expand(sp.series(sp.expand(Z3 * (Za * Y + ZGJ * nf / 2 * a0 * l1n)), a, 0, 3).removeO())
    rhs1 = ser(rhs.coeff(a, 1), 0)
    print("rhs a^1: poles", sp.factor(rhs1.coeff(ep, -1)), " finite", sp.factor(rhs1.coeff(ep, 0)))
    rhs2 = ser(rhs.coeff(a, 2), 0)
    rres = {}
    for nm, m, g in (("C_F n_f", (1, 0, 1), gF), ("C_A n_f", (0, 1, 1), gA)):
        c = coeffs(rhs2, [m])[m]
        print("rhs a^2 %s: 1/ep^2 %s ; 1/ep %s" % (nm, sp.factor(c.coeff(ep, -2)), sp.factor(c.coeff(ep, -1))))
        gs = sp.solve(c.coeff(ep, -1), g)
        print("   fitted Z_GJ coefficient", g, "=", gs)
        fin = sp.expand(c.subs(g, gs[0]).coeff(ep, 0))
        rres[nm] = fin
        print("   finite", sp.collect(fin, eta))
    larr = {"C_F n_f": -sp.Rational(53, 3) + 8 * z3, "C_A n_f": lar["C_A n_f"]}
    for k in rres:
        print("   Larin rhs %s: diff %s ; Z_5^s %s = rhs - lhs = %s" % (k, sp.simplify(rres[k] - larr[k]), k,
                                                                   sp.simplify(rres[k] - res[k])))


if __name__ == "__main__":
    main()
    print("missing graphs:", len(MISSING), MISSING[:5])
