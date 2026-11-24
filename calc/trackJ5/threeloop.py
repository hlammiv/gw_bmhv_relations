"""J5 reduced three-loop test: the Tr Y^4 Tr Y^2 part of the renormalized transverse photon form factor T at three
loops, general xi, BMHV (Papers I/II counterterms) and NDR.

Classes (units a^3 TrY^4 TrY^2):
  X3: the three two-loop orderings with the internal photon dressed by the one-loop right-handed bubble  (Q^2)^{-3ep}
  X2: same orderings, internal photon carrying the one-loop photon counterterms (S^1_sct + S^1_fct)     (Q^2)^{-2ep}
  X1: one-loop loop with the two-loop Y^2 TrY^2 fermion counterterms (kinetic on both segments, vertex) (Q^2)^{-ep}
Dressed weight (P X P)/k^4, X = x1 kbar kbar + x2 gbar (units a TrY^2), derived in trackJ5_beta3.tex Sec. 3:
  BMHV: x1 = -Gr (2-d)/(d-1) - 2/(3ep),  x2 = -Gr (d/2 kbar^2 + khat^2)/(d-1) + (2 kbar^2 + khat^2)/(3ep) + kbar^2/3
  NDR : X = x (k^2 g - k k),  x = -Gr (d-2)/(d-1) + 2/(3ep)          (X1 = 0 identically in NDR: Ward identity)
  Gr = G(1,1) (k^2)^{-ep} = ex/ep (Forcer).
Prediction (rg_predict.py): the L, L^2, L^3 coefficients of T_B^(3)[T4T2] equal NDR's at every xi; NDR's satisfy
  L: -b0 t20 + b2N[T4T2],  L^2: -b0 b1/2,  with b0 = -2/3 T2, b1 = -2 T4, b2N[T4T2] = 11/9 (literature).
Run in chunks: python3 -I threeloop.py BMHV|NDR  (caches per FORM run in fw/), then python3 -I threeloop.py sum
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipe as M, sympy as sp
ep, xi = M.ep, M.xi
L = sp.Symbol('L')
rb, Gr, u = sp.symbols('rb Gr u')      # rb = kbar^2, u = 1/k^2
D = 1 / u
d = 4 - 2 * ep
c = 1 - xi


def weights(sch):
    if sch == "BMHV":
        rh = D - rb
        x1 = -Gr * (2 - d) / (d - 1) - sp.Rational(2, 3) / ep
        x2 = -Gr * (d / 2 * rb + rh) / (d - 1) + (2 * rb + rh) / (3 * ep) + rb / 3
        return {"F": sp.expand(x2 * u**2),
                "G": sp.expand((x1 - 2 * c * (x1 * rb + x2) * u + c**2 * (x1 * rb**2 + x2 * rb) * u**2) * u**2)}
    x = -Gr * (d - 2) / (d - 1) + sp.Rational(2, 3) / ep
    return {"F": sp.expand(x * u), "G": sp.expand(-x * u**2)}


def dressed(sch, verbose=True):
    W = weights(sch)
    X = {3: 0, 2: 0}
    for part, w in W.items():
        pol = sp.Poly(w, rb, Gr, u)
        for (b, g, m), co in pol.terms():
            assert m >= 1 and not co.has(u), (b, g, m, co)
            tot = 0
            for i, s in enumerate(M.diagrams(2)):
                tag = "x3_%s_%s_b%d_g%d_m%d_%d" % (sch, part, b, g, m, i)
                num = ("(lb2.lb2)^%d" % b) if b else "1"
                if sch == "NDR":
                    assert b == 0
                phw = {part: num + "/{r}.{r}^%d" % m}
                r = M.run(2, s, tag, 5 if g else 4, [(part,)], scheme=sch, phw=phw, exins=bool(g))
                tot += r[(part,)]
            coef = co / ep if g else co
            X[3 if g else 2] += sp.expand(coef * tot)
            if verbose:
                print("  done", sch, part, (b, g, m), flush=True)
    return M.trunc(X[3], 0), M.trunc(X[2], 0)


def scale(x, j):
    return M.trunc(sp.expand(x * sp.series(sp.exp(-j * ep * L), ep, 0, 6).removeO()), 0)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "sum"
    if what in ("BMHV", "NDR"):
        X3, X2 = dressed(what)
        json.dump({"X3": str(X3), "X2": str(X2)}, open(os.path.join(M.WORK, "x32_%s.json" % what), "w"))
        sys.exit(0)
    res = {}
    tw = json.load(open(os.path.join(M.WORK, "twoloop.json")))
    for sch in ("BMHV", "NDR"):
        dd = json.load(open(os.path.join(M.WORK, "x32_%s.json" % sch)))
        X3, X2 = sp.sympify(dd["X3"]), sp.sympify(dd["X2"])
        if sch == "BMHV":
            F0, Fs1, Fs2 = (sp.sympify(tw[sch][k]) for k in ("F0", "Fs1", "Fs2"))
            cpv = -(24 * xi**2 - 3 * xi - 1) / (180 * ep)
            cpk = cpv + (153 + 4 * xi + 3 * xi**2) / (720 * ep) + (471 * xi**2 - 92 * xi + 1221) / sp.Integer(43200)
            X1 = M.trunc(-cpk * (Fs1 + Fs2) + 2 * cpv * F0, 0)
        else:
            X1 = sp.Integer(0)
        print("====", sch, "(units a^3 TrY^4 TrY^2)")
        for nm, X in (("X3 bubble", X3), ("X2 photon c.t.", X2), ("X1 2-loop fermion c.t.", X1)):
            print("  %-24s poles %s ; ep^0 %s" % (nm, [sp.factor(X.coeff(ep, n)) for n in (-3, -2, -1)],
                                                  sp.collect(X.coeff(ep, 0), xi)))
        bare = sp.expand(scale(X3, 3) + scale(X2, 2) + scale(X1, 1))
        for n in (-3, -2, -1):
            print("  1/ep^%d: L-dependence %s" % (-n, sp.factor(bare.coeff(ep, n) - bare.coeff(ep, n).subs(L, 0))),
                  "; local pole", sp.factor(bare.coeff(ep, n).subs(L, 0)))
        fin = sp.expand(bare.coeff(ep, 0))
        logs = {k: sp.factor(fin.coeff(L, k)) for k in (1, 2, 3)}
        print("  renormalized logs: L^1", logs[1], "; L^2", logs[2], "; L^3", logs[3])
        res[sch] = {"logs": {k: str(v) for k, v in logs.items()}, "pole": [str(bare.coeff(ep, n).subs(L, 0)) for n in (-3, -2, -1)],
                    "const": str(fin.subs(L, 0))}
    # comparison and RG
    print("==== comparison")
    for k in (1, 2, 3):
        print("  L^%d: BMHV - NDR =" % k, sp.simplify(sp.sympify(res["BMHV"]["logs"][k]) - sp.sympify(res["NDR"]["logs"][k])))
    tN2 = sp.sympify(tw["NDR"]["ren"]).subs(L, 0)
    tB2 = sp.sympify(tw["BMHV"]["ren"]).subs(L, 0)
    b0, b1 = -sp.Rational(2, 3), -2                  # per unit T2, T4
    lN = sp.sympify(res["NDR"]["logs"][1])
    lB = sp.sympify(res["BMHV"]["logs"][1])
    print("  NDR: b2N[T4T2] from L^1 = L1 + b0 t20 =", sp.nsimplify(sp.expand(lN + b0 * tN2)), " (literature 11/9)")
    print("  NDR: L^2 vs -b0 b1/2 =", res["NDR"]["logs"][2], "vs", -b0 * b1 / 2)
    # BMHV RG (rg_predict.py): L^1 = -b0 t20^B + b2B + b0 xi d_xi t20^B  (beta_xi^B = 2 b0 a xi acting on a^2 t20^B(xi))
    b2B = sp.expand(lB + b0 * tB2 - b0 * xi * sp.diff(tB2, xi))
    print("  BMHV: b2B[T4T2] extracted from L^1 with the BMHV RG equation =", sp.factor(b2B),
          " ; prediction 11/9 - 199/324 =", sp.Rational(11, 9) - sp.Rational(199, 324))
    print("  BMHV: same extraction WITHOUT the beta_xi d_xi term (caveat-(iv) bookkeeping):", sp.factor(sp.expand(lB + b0 * tB2)))
    json.dump(res, open(os.path.join(M.WORK, "threeloop.json"), "w"), default=str)
    # cross-check with 2312.11291 (xi = 1): invariant -1/4 Fbar^2 c.t. (B,A)^{3,inv} T4T2 parts and the non-evanescent
    # breaking (1/2) Abar dbar^2 Abar c.t. (Abar^{3,break}, enters T with coefficient +1 like (5xi+17)/48 at two loops)
    pB = [sp.sympify(x) for x in res["BMHV"]["pole"]]
    ct2 = sp.Rational(4, 162) * (-5)
    ct1 = -sp.Rational(61, 1620) + sp.Rational(79, 1080)
    print("  2312.11291 check at xi=1: needed T_ct 1/ep^2 =", -pB[1].subs(xi, 1), "vs", ct2,
          "; 1/ep =", -pB[2].subs(xi, 1), "vs", ct1)
