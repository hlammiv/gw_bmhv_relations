"""Referee analysis for J13 (uses only refJ13/res/*.json).  python3 -I analyze.py [vertex|photon]"""
import sys, os
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref import get, ep, eta

a, nf, x = sp.symbols("a n_f x")
z3 = sp.zeta(3)


def ser(e, n):
    return sp.series(sp.expand(e), ep, 0, n).removeO()


def vertex():
    T, _ = get("TREE")
    tr = {("A", "P1"): T["AP1"], ("A", "P2"): T["AP2"], ("V", "P1"): T["VP1"], ("V", "P2"): T["VP2"]}
    N = {}
    for o in "AV":
        for c in ("1", "2", "f"):
            t, n = get("Q%s%s" % (c, o))
            for p in ("P1", "P2"):
                N[(o, c, p)] = ser(sp.simplify(t[p] / tr[(o, p)]), 3)
    print("one-loop, tree-normalized, through ep^1:")
    for k in sorted(N):
        if k[1] == "1":
            print("  ", k, sp.collect(sp.expand(ser(N[k], 2)), ep))
    # self-energy: Z2 pole check
    S, _ = get("S1")
    print("   self-energy S1 (tr Qslash Sigma / 4):", sp.collect(ser(S["PS"] / 4, 1), ep))
    z1, z2, z2f, zms = sp.symbols("z1 z2 z2f zms")
    for mode in ("worker-style: ratio of bare vertices, no Z2", "renormalized: Z2 (Z5 Z_MS Gamma_A - Gamma_V)"):
        print("\n==", mode)
        for p in ("P1", "P2"):
            F = {}
            for o in "AV":
                g1 = N[(o, "1", p)]
                g1L = g1.subs(eta, 1)                 # Landau part (multiplied by a0)
                g1x = sp.expand(-sp.diff(g1, eta))    # coefficient of x = 1 - eta (x0 a0 = x a)
                assert sp.expand(g1 - g1L - (1 - eta) * g1x) == 0
                Za = 1 + sp.Rational(4, 3) * nf * a / ep
                F[o] = 1 + a * (Za * g1L + (1 - eta) * g1x) + a**2 * (N[(o, "2", p)] + nf * N[(o, "f", p)])
            Z5 = 1 + z1 * a + (z2 + nf * z2f) * a**2
            ZMS = 1 + nf * zms * a**2 / ep
            Z2 = 1 - (1 - eta) * a / ep if mode.startswith("ren") else 1
            Dd = sp.expand(Z2 * (Z5 * ZMS * F["A"] - F["V"]))
            d1 = ser(Dd.coeff(a, 1), 1)
            s1 = sp.solve(d1.coeff(ep, 0), z1)[0]
            d2 = sp.expand(Dd.coeff(a, 2).subs(z1, s1))
            d2 = sp.expand(sp.series(d2, ep, 0, 1).removeO())
            c0 = d2.coeff(nf, 0)
            cf = d2.coeff(nf, 1)
            pol0 = [sp.factor(c0.coeff(ep, -k)) for k in (2, 1)]
            sz2 = sp.solve(c0.coeff(ep, 0), z2)[0]
            szms = sp.solve(cf.coeff(ep, -1), zms)
            sz2f = sp.solve(cf.coeff(ep, 0), z2f)[0]
            print("  %s: z1 = %s ; a^2 no-n_f poles (1/ep^2, 1/ep) = %s ; z2 = %s ; z2 at eta=1-x: %s"
                  % (p, s1, pol0, sp.factor(sz2), sp.expand(sz2.subs(eta, 1 - x))))
            print("      n_f: 1/ep^2 = %s ; Z_MS pole zms = %s ; z2f = %s"
                  % (sp.factor(cf.coeff(ep, -2)), szms, sp.factor(sz2f)))
    # matrix statement: with Z5 = 1 - 4a + (22 + 4/9 nf) a^2, Z_MS = 1 - 8/3 nf a^2/ep the residual must vanish
    PSq, _ = get("PSq")
    print("\npure-singlet two-loop quark graphs, P1/tree:", sp.collect(ser(sp.simplify(PSq["P1"] / T["AP1"]), 1), ep),
          " P2/tree:", sp.collect(ser(sp.simplify(PSq["P2"] / T["AP2"]), 1), ep))


def photon():
    L1 = get("L1")[0]["PG"]; R0 = get("R0")[0]["PG"]
    L10 = L1.subs(ep, 0); kap = L10 / R0.subs(ep, 0)
    print("L1(0) =", L10, " R0(0) =", R0.subs(ep, 0), " kappa =", kap, " |L1(0)/3!| = |R0(0)|:", abs(L10) / 6 == abs(R0.subs(ep, 0)))
    l1 = sp.expand(L1 / L10)
    l2 = sp.expand(get("L2")[0]["PG"] / L10)
    print("graphs: L2", get("L2")[1], " VP", get("VP")[1], " LbL", get("LbL")[1], " R2", get("R2")[1])
    print("l2 = L2/L1(0) =", sp.collect(ser(l2, 2), ep), "  eta-free:", eta not in l2.free_symbols)
    lvp = sp.expand(get("VP")[0]["PG"] / L10)
    llb = sp.expand(get("LbL")[0]["PG"] / L10)
    r2 = sp.expand(kap * get("R2")[0]["PG"] / L10)
    print("eta-free VP, LbL, R2:", [eta not in e.free_symbols for e in (lvp, llb, r2)])
    zv, zl, g = sp.symbols("zv zl g")
    vp = ser(lvp + sp.Rational(4, 3) / ep * l2 + zv / ep * l1, 1)
    lb = ser(llb + zl / ep * l1, 1)
    rh = ser(r2 + g / ep * l1, 1)
    out = {}
    for nm, e, s in (("VP ", vp, zv), ("LbL", lb, zl), ("rhs", rh, g)):
        sol = sp.solve(e.coeff(ep, -1), s)[0]
        e2 = sp.expand(e.subs(s, sol))
        out[nm] = (sol, sp.nsimplify(sp.simplify(e2.coeff(ep, 0))))
        print(nm, ": 1/ep^3,1/ep^2 =", [sp.simplify(e2.coeff(ep, -k)) for k in (3, 2)], "; pole constant =", sol,
              "; finite =", sp.simplify(e2.coeff(ep, 0)))
    zs = out["VP "][0] + out["LbL"][0]
    lhs = sp.simplify(out["VP "][1] + out["LbL"][1])
    print("Z_MS^s a^2 n_f/ep:", zs, " (Larin QED image 10/3)")
    print("lhs a^2 n_f:", lhs, " (Larin QED image -349/9 + 16 z3):", sp.simplify(lhs - (-sp.Rational(349, 9) + 16 * z3)) == 0)
    print("rhs a^2 n_f:", out["rhs"][1], " (-106/3 + 16 z3):", sp.simplify(out["rhs"][1] - (-sp.Rational(106, 3) + 16 * z3)) == 0)
    print("Z_GJ a/ep:", out["rhs"][0], " (12)")
    print("Z_5^s a^2 n_f = rhs - lhs:", sp.simplify(out["rhs"][1] - lhs), " (31/9);  VP share:", -out["VP "][1],
          " LbL+box share:", sp.simplify(out["rhs"][1] - out["LbL"][1]))


if __name__ == "__main__":
    m = sys.argv[1] if len(sys.argv) > 1 else "all"
    if m in ("vertex", "all"):
        vertex()
    if m in ("photon", "all"):
        photon()
