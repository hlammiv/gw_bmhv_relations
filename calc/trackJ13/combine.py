"""
J13 (a): assemble QED results.
  photon states:  Larin's lhs <A J5 A> and rhs <A K A> (QED limit of hep-ph/9302240 eqs. lhsres, rhsres)
                  -> Z_MS^s (n_f pole), Z_GJ, Z_5^s through a^2 (abelian part)
  quark states:   non-singlet axial vs vector vertex -> Z_MS^ns, Z_5^ns through a^2 (abelian part)
                  pure-singlet graphs -> pole and finite part
QED dictionary (Larin's own, l.669ff): C_A = 0, C_F = 1, Larin's n_f -> 2 n_f (T_F = 1).
Run after photon.py / quark.py have filled results/.
"""
import json
import os
import sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import photon  # noqa: E402
import quark  # noqa: E402

ep, eta, a, nf = sp.symbols("ep eta a n_f")
z3 = sp.zeta(3)


def trunc(e, n):
    """Laurent polynomial in ep truncated after ep^n (inputs are Laurent polynomials)."""
    e = sp.expand(e)
    return sp.Add(*[e.coeff(ep, k)*ep**k for k in range(-4, n + 1)])


def ser(x, n=1):
    return trunc(x, n - 1)


def tot(cls):
    s = 0
    for i, g in enumerate(photon.graphs(cls)):
        f = os.path.join(HERE, "results", "%s_%02d.json" % (cls, i))
        if not os.path.exists(f):
            return None
        d = json.load(open(f))
        s += sp.sympify(d["res"]["PG"], locals={"ep": ep, "eta": eta})
    return sp.expand(s)


def photon_part():
    L1, L2, L3a, L3b, L3c, L3d, R0, R2 = [tot(c) for c in
                                          ("L1", "L2", "L3a", "L3b", "L3c", "L3d", "R0", "R2")]
    print("L3d (Furry, must vanish):", None if L3d is None else sp.simplify(L3d))
    c = sp.expand(L1).coeff(ep, 0)
    kap = c / sp.expand(R0).coeff(ep, 0)
    print("LO: L1(0) =", c, " R0(0) =", sp.expand(R0).coeff(ep, 0), " kappa =", kap)
    print("L2/L1(0) at ep^0:", sp.expand(L2.coeff(ep, 0)/c), " (Larin: 4 C_F; eta-free:",
          not L2.has(eta), ")")
    Za = 1 + sp.Rational(4, 3)*nf*a/ep + (sp.Rational(16, 9)*nf**2/ep**2 + 2*nf/ep)*a**2
    zs, g1 = sp.symbols("zs g1")
    Zms = 1 + a**2*zs/ep
    ZGJ = g1*a/ep
    L3 = (L3a if L3a is not None else 0) + nf*(L3b + L3c)
    # one flavour per closed loop computed; overall n_f of J-loop factored out (divided below)
    lhs = Zms*(a*L1 + a**2*Za*L2 + a**3*Za**2*L3)
    rhs = kap*a*(R0 + a**2*Za**2*nf*R2 + ZGJ*nf*(a*L1 + a**2*L2))
    lhs = sp.expand(lhs)
    rhs = sp.expand(rhs)
    out = {}
    for name, X, unk in (("lhs", lhs, zs), ("rhs", rhs, g1)):
        X3 = sp.expand(X.coeff(a, 3))
        X3s = trunc(X3, 0)
        pole = sp.expand(X3s.coeff(ep, -1))
        p2 = sp.expand(X3s.coeff(ep, -2))
        sol = sp.solve(pole, unk)
        print(name, ": 1/ep^2 at a^3:", sp.simplify(p2), "; pole solved for", unk, "=", sol)
        X3f = trunc(X3.subs(unk, sol[0]), 0)
        assert sp.simplify(X3f.coeff(ep, -1)) == 0
        out[name] = (trunc(X.coeff(a, 1), 0).coeff(ep, 0), trunc(X.coeff(a, 2), 0).coeff(ep, 0),
                     sp.nsimplify(sp.expand(X3f.coeff(ep, 0)), [z3]), sol[0])
    n = out["lhs"][0]
    l1, l2 = sp.nsimplify(out["lhs"][1]/n), sp.expand(out["lhs"][2]/n)
    r1, r2 = sp.nsimplify(out["rhs"][1]/n), sp.expand(out["rhs"][2]/n)
    print("normalized lhs = 1 + a*(%s) + a^2*(%s)" % (l1, sp.collect(l2, [nf, eta])))
    print("   Larin QED   = 1 + a*4 + a^2*(-6 + 2 n_f(-349/18 + 8 z3)) =",
          sp.expand(-6 + 2*nf*(sp.Rational(-349, 18) + 8*z3)))
    print("normalized rhs = 1 + a*(%s) + a^2*(%s)" % (r1, sp.collect(r2, nf)))
    print("   Larin QED   = 1 + a^2*2 n_f(-53/3 + 8 z3) =", sp.expand(2*nf*(sp.Rational(-53, 3) + 8*z3)))
    Z5 = sp.expand(sp.series((1 + a*r1 + a**2*r2)/(1 + a*l1 + a**2*l2), a, 0, 3).removeO())
    print("Z_5^s(QED) =", sp.collect(Z5, a), "  Larin QED: 1 - 4a + a^2 (22 + 31/9 n_f)")
    print("Z_MS^s pole coefficient (a^2/ep):", out["lhs"][3], " Larin QED: 10/3 n_f")
    print("Z_GJ (a/ep), physical normalization (kappa x our-unit coefficient):", sp.simplify(kap*out["rhs"][3]), " Larin: 12 C_F")
    return Z5


def quark_part():
    M = quark.gram()
    res = {}
    for cls in ("NS1", "NS2", "NSf", "PS"):
        ops = ("A",) if cls == "PS" else ("A", "V")
        for o in ops:
            v = {"P1": 0, "P2": 0}
            ok = True
            for i, g in enumerate(quark.graphs(cls)):
                f = os.path.join(HERE, "results", "q%s_%s_%02d.json" % (cls, o, i))
                if not os.path.exists(f):
                    ok = False
                    break
                d = json.load(open(f))
                for k in v:
                    v[k] += sp.sympify(d["res"][k], locals={"ep": ep, "eta": eta})
            if not ok:
                continue
            Mi = M[o].subs(sp.Symbol("D"), 4 - 2*ep).inv()
            Mi = Mi.applyfunc(lambda x: sp.series(sp.factor(x), ep, 0, 5).removeO())
            cvec = Mi*sp.Matrix([v["P1"], v["P2"]])
            res[(cls, o)] = [trunc(x, 1) for x in cvec]
    for k, v in res.items():
        print(k, "bare Gram form factors, POLES ONLY [gamma^mu-type, p^mu pslash-type]:",
              [[sp.expand(x).coeff(ep, -2), sp.expand(x).coeff(ep, -1)] for x in v])
    return res


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("photon", "all"):
        photon_part()
    if what in ("quark", "all"):
        quark_part()


def zns(res):
    """SUPERSEDED (referee J13): compares bare vertices without Z_2; kept for the record, not called.
    Use zns_proj.extract."""
    if ("NS2", "A") not in res:
        print("NS2 missing")
        return
    z1, z2, zp = sp.symbols("z1 z2 zp")
    Za = 1 + sp.Rational(4, 3)*nf*a/ep
    for i in (0, 1):
        A = (1 if i == 0 else 0) + a*Za*res[("NS1", "A")][i] + a**2*(res[("NS2", "A")][i]
                                                                       + nf*res[("NSf", "A")][i])
        V = (1 if i == 0 else 0) + a*Za*res[("NS1", "V")][i] + a**2*(res[("NS2", "V")][i]
                                                                       + nf*res[("NSf", "V")][i])
        if i == 0:
            X = sp.expand((1 + z1*a + z2*a**2)*(1 + zp*a**2/ep)*A - V)
            X = sp.expand(X)
            s1 = sp.solve(trunc(X.coeff(a, 1), 0).coeff(ep, 0), z1)[0]
            print('   a^1 pole (must vanish):', sp.simplify(trunc(X.coeff(a, 1), 0).coeff(ep, -1)))
            X2 = trunc(X.coeff(a, 2).subs(z1, s1), 0)
            print('   a^2 double pole (must vanish):', sp.simplify(X2.coeff(ep, -2)))
            sp_ = sp.solve(X2.coeff(ep, -1), zp)[0]
            s2 = sp.solve(X2.coeff(ep, 0).subs(zp, sp_), z2)[0]
            print("NS (gamma^mu form factor): Z5 = 1 + (%s) a + (%s) a^2 ;  Z_MS^ns pole a^2/ep: %s"
                  % (s1, sp.collect(sp.expand(s2), nf), sp_))
            print("   Larin QED: Z5^ns = 1 - 4a + (22 + 4/9 n_f) a^2 ; Z_MS^ns = 1 - (8/3) n_f a^2/ep")
            sol = (s1, s2, sp_)
        else:
            X = sp.expand((1 + sol[0]*a + sol[1]*a**2)*(1 + sol[2]*a**2/ep)*A - V)
            X = sp.expand(X)
            print("NS (p^mu pslash form factor) residual, must vanish at ep^0:",
                  [sp.simplify(trunc(X.coeff(a, k), 0)) for k in (1, 2)])
    if ("PS", "A") in res:
        ps = res[("PS", "A")]
        print("pure singlet (bare, tree units): gamma^mu:", sp.collect(ps[0], ep), " pslash:",
              sp.collect(ps[1], ep))
        print("   expected pole of Z^s/Z^ns (QED): + 6 n_f a^2/ep  -> bare PS pole -6/ep per flavour")


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "zns":
    # revised after the referee report: the old zns() compared bare vertices without Z_2 and is
    # superseded by zns_proj.extract (Z_2 and xi renormalization included); only poles are printed
    # for bare Gram form factors (their finite parts depend on the incomplete D-dim basis).
    res = quark_part()
    print("pure singlet (bare) poles, tree units:", [sp.expand(x).coeff(ep, -1) for x in res[("PS", "A")]])


def split():
    """n_f part of the lhs split into VP class (+ coupling counterterm) and LbL class; each
    with its own share of the Z_MS^s pole; rhs box separately."""
    L1, L2, L3b, L3c = [tot(c) for c in ("L1", "L2", "L3b", "L3c")]
    c = sp.expand(L1).coeff(ep, 0)
    for name, X in (("VP  ", trunc(L3b + sp.Rational(4, 3)/ep*L2, 0)), ("LbL ", trunc(L3c, 0))):
        pole = sp.expand(X).coeff(ep, -1)
        z = -pole/sp.expand(L1).coeff(ep, 0)
        fin = trunc(X + z/ep*L1, 0)
        print(name, "Z_MS^s pole share (a^2 n_f/ep):", sp.nsimplify(z), "; 1/ep^2:", sp.expand(X).coeff(ep, -2),
              "; finite share (lhs, normalized, a^2 n_f):", sp.nsimplify(sp.expand(fin.coeff(ep, 0)/c), [z3]))


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "split":
    split()
