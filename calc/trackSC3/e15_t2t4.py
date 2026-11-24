"""SC3 item (2b): z_A^(3)[T2T4](xi), the constant three-loop conversion term of the abelian photon in the Tr Y^2 Tr Y^4
structure, second code for the referee's calc/refJ5/const3.py (not imported).

Engine e15pipe.py (adapted copy of the WORKER's calc/trackJ5/pipe.py) with the SC3 moment table; the class
decomposition and the dressed-photon weights are those of the worker's calc/trackJ5/threeloop.py (copied below:
`weights`, `dressed`), extended to return the longitudinal component Q.Pi.Q, which the worker's run did not keep.
So this is the worker's method re-run with both projections; it is independent of the referee's engine
(explicit inner loop, own hat moments) but NOT a third method.

Classes (units a^3 T2 T4): X3 two-loop orderings with the bubble-dressed photon, X2 the same with the one-loop photon
counterterms, X1 one-loop graph with the two-loop Y^2 TrY^2 fermion counterterms (BMHV only).
z_A^(3)[T2T4] = [T_B^(3) - T_N^(3)]_{L=0} with T_B fully renormalized: MS-bar poles removed and the finite counterterm
that restores transversality, F_ct = -(longitudinal constant) (it enters T with coefficient +1, as (5xi+17)/48 at two
loops), i.e.  z_A^(3) = const[(A-B)/3]_BMHV - const[B]_BMHV - const[(A-B)/(d-1)]_NDR.
usage: python3 -I e15_t2t4.py NDR | BMHV | sum
"""
import os, sys, json
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e15pipe as M
ep, xi = M.ep, M.xi
rb, Gr, u = sp.symbols('rb Gr u')      # rb = kbar^2, u = 1/k^2, Gr = G(1,1)(k^2)^-ep = ex/ep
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


def tr(x, n=0):
    # series first: the dressed-photon coefficients carry 1/(3-2ep); a bare .coeff(ep, k) would silently drop them
    # (first version of this script did that and lost the whole X3 class)
    return sp.expand(sp.series(sp.expand(x), ep, 0, n + 1).removeO())


def dressed(sch, verbose=True):
    W = weights(sch)
    X = {3: [0, 0], 2: [0, 0]}
    for part, w in W.items():
        pol = sp.Poly(w, rb, Gr, u)
        for (b, g, m), co in pol.terms():
            assert m >= 1 and not co.has(u)
            tot = [0, 0]
            for i, s in enumerate(M.diagrams(2)):
                tag = "t24_%s_%s_b%d_g%d_m%d_%d" % (sch, part, b, g, m, i)
                num = ("(lb2.lb2)^%d" % b) if b else "1"
                phw = {part: num + "/{r}.{r}^%d" % m}
                r = M.run(2, s, tag, 5 if g else 4, [(part,)], scheme=sch, phw=phw, exins=bool(g))
                for comp in (0, 1):
                    tot[comp] += r[(part,)][comp]
            coef = co / ep if g else co
            for comp in (0, 1):
                X[3 if g else 2][comp] += sp.expand(coef * tot[comp])
            if verbose:
                print("  done", sch, part, (b, g, m), flush=True)
    return X


if __name__ == "__main__":
    what = sys.argv[1]
    if what in ("NDR", "BMHV"):
        dressed(what); sys.exit(0)
    fin = {}
    for sch in ("BMHV", "NDR"):
        X = dressed(sch, verbose=False)
        F0 = M.run(1, ["E1", "E2"], "t24_o_" + sch, 5, [()], scheme=sch)[()]
        for comp in (0, 1):
            X1 = 0
            if sch == "BMHV":
                Fs = [M.run(1, ["E1", "E2"], "t24_o_BMHV_s%d" % s, 5, [()], scheme=sch, ins=(s,))[()][comp] for s in (1, 2)]
                cpv = -(24 * xi**2 - 3 * xi - 1) / (180 * ep)
                cpk = cpv + (153 + 4 * xi + 3 * xi**2) / (720 * ep) + (471 * xi**2 - 92 * xi + 1221) / sp.Integer(43200)
                X1 = -cpk * (Fs[0] + Fs[1]) + 2 * cpv * F0[comp]
            tot = tr(X[3][comp] + X[2][comp] + X1, 0)
            fin[(sch, comp)] = sp.expand(tot.coeff(ep, 0))
            print(sch, "transverse" if comp == 0 else "longitudinal", ": poles [1/ep^3,1/ep^2,1/ep] (L = 0):",
                  [sp.factor(tot.coeff(ep, n)) for n in (-3, -2, -1)])
            print("    constant:", sp.collect(fin[(sch, comp)], xi))
    zA = sp.expand(fin[("BMHV", 0)] - fin[("BMHV", 1)] - fin[("NDR", 0)])
    ref = -(83087 * xi**2 - 61969 * xi + 192617) / sp.Integer(4374000)
    print("NDR longitudinal constant (must vanish):", fin[("NDR", 1)])
    print("F^{3,break}[T2T4](xi) = -(BMHV longitudinal constant) =", sp.factor(-fin[("BMHV", 1)]),
          "  [referee: (3994 xi^2 - 2075 xi - 46172)/583200]")
    print("NDR constant t30[T2T4] =", fin[("NDR", 0)], "  [referee: 152 z3/9 - 3701/162]")
    print("z_A^(3)[T2T4](xi) =", sp.factor(zA))
    print("   minus the referee's -(83087 xi^2 - 61969 xi + 192617)/4374000 :", sp.simplify(zA - ref))
    print("four-loop xi-term from it: b0 d1 xi with d1 = -dz_A^(3)/dxi|linear ... coefficient of xi in z_A^(3):", zA.coeff(xi, 1),
          " -> -(2/3) x that =", -sp.Rational(2, 3) * zA.coeff(xi, 1), " [referee: -61969/6561000]")
