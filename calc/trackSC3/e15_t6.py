"""SC3 item (2a): the Tr Y^6 part of the three-loop transverse photon of abelian chiral QED at general xi,
BMHV (Papers I/II counterterms) and NDR.  Second code for the referee's calc/refJ5/eng6.py, run6.py (not imported).
Engine: e15pipe.py (adapted copy of the worker's calc/trackJ5/pipe.py) with the SC3 moment table (mom.py).
Graph list, counterterm classes and assembly written here.

Graphs (units a^3 T6, T6 = Tr Y^6; one right-handed loop, E1, E2 and internal photons on it):
  X3: 15 orderings of {E2, 2 unlabelled photons with unordered ends} after E1; photon parts FF, FG, GF, GG with
      weight (1-xi)^(number of G);                                             scaling (Q^2)^(-3 ep)
  X2: 3 two-loop orderings x {kinetic counterterm on each of the 4 segments, vertex counterterm at each of the
      4 vertices}, one-loop Y^2 counterterms c_v = -xi/ep, c_k = c_v + (5+xi)/6;   (Q^2)^(-2 ep)
  X1: one-loop graph with (i) the two-loop Y^4 counterterms c_v'', c_k'' (E14/B9/F9: Paper II at general xi),
      (ii) two one-loop counterterms: k k on the same segment (2), k k on different segments (1),
      k x v (2 x 2), v v (1);                                                      (Q^2)^(-ep)
  Rules (e15pipe docstring): kinetic insertion -> (-c_k) qbar^2/q^2 on the segment (NDR: -c_k), vertex -> c_v.
  NDR: c_k = c_v and qbar^2/q^2 -> 1, so in X2 sum_s(-c_k) + 4 c_v = 0 and in X1
  -c''(2) + 2 c'' + c^2 (3 - 4 + 1) = 0 identically: only X3 is run [P].
usage: python3 -I e15_t6.py NDR | BMHV1 | BMHV2 | sum
"""
import itertools, os, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e15pipe as M
ep, xi = M.ep, M.xi
L = sp.Symbol("L"); R = sp.Rational


def orderings(nph):
    labs = ["E2"] + ["P%d%s" % (j, s) for j in range(nph) for s in "ab"]
    out = []
    for perm in itertools.permutations(labs):
        pos = {v: i for i, v in enumerate(perm)}
        if any(pos["P%da" % j] > pos["P%db" % j] for j in range(nph)):
            continue                                   # photon ends unordered
        if any(pos["P%da" % j] > pos["P%da" % (j + 1)] for j in range(nph - 1)):
            continue                                   # photons unlabelled
        out.append(["E1"] + list(perm))
    return out


O3, O2, O1 = orderings(2), orderings(1), ["E1", "E2"]
assert len(O3) == 15 and len(O2) == 3
P2 = [("F", "F"), ("F", "G"), ("G", "F"), ("G", "G")]
P1 = [("F",), ("G",)]


def wsum(r, comp):
    return sum((1 - xi)**k.count("G") * v[comp] for k, v in r.items())


def tr(x, n=0):
    x = sp.expand(x)
    return sum(x.coeff(ep, k) * ep**k for k in range(-8, n + 1))


def scale(x, j):
    return tr(sp.expand(x * sum((-j * ep * L)**k / sp.factorial(k) for k in range(8))), 0)


def genuine(sch, lo=0, hi=15):
    return [M.run(3, O3[i], "t6_%s_g%02d" % (sch, i), 4, P2, scheme=sch) for i in range(lo, hi)]


def cts():
    sch = "BMHV"
    G2 = [M.run(2, s, "t6_h%d" % i, 5, P1, scheme=sch) for i, s in enumerate(O2)]
    G2s = [[M.run(2, s, "t6_h%d_s%d" % (i, k), 5, P1, scheme=sch, ins=(k,)) for k in (1, 2, 3, 4)] for i, s in enumerate(O2)]
    F0 = M.run(1, O1, "t6_o", 6, [()], scheme=sch)
    Fs = [M.run(1, O1, "t6_o_s%d" % k, 6, [()], scheme=sch, ins=(k,)) for k in (1, 2)]
    Fss = [M.run(1, O1, "t6_o_s%d%d" % kk, 6, [()], scheme=sch, ins=kk) for kk in ((1, 1), (2, 2), (1, 2))]
    return G2, G2s, F0, Fs, Fss


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "NDR":
        genuine("NDR"); sys.exit(0)
    if what.startswith("BMHV"):
        lo, hi = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 15)
        if what == "BMHV1":
            cts()
        genuine("BMHV", lo, hi); sys.exit(0)
    fin = {}
    for sch in ("NDR", "BMHV"):
        G3 = genuine(sch)
        for comp, cname in ((0, "transverse"), (1, "longitudinal Q.Pi.Q")):
            X3 = tr(sum(wsum(g, comp) for g in G3), 0)
            X2 = X1 = sp.Integer(0)
            if sch == "BMHV":
                G2, G2s, F0, Fs, Fss = cts()
                cv = -xi / ep; ck = cv + (5 + xi) / 6
                cv2 = xi**2 / (2 * ep**2) + (9 * (1 + xi) - xi**2) / (12 * ep)
                ck2 = cv2 - xi * (17 + 3 * xi) / (24 * ep) - (3 * xi**2 + 519 * xi + 4558) / sp.Integer(1440)
                X2 = sum(-ck * sum(wsum(g, comp) for g in G2s[i]) + 4 * cv * wsum(G2[i], comp) for i in range(3))
                f0 = F0[()][comp]; fs = [f[()][comp] for f in Fs]; fss = [f[()][comp] for f in Fss]
                X1 = (-ck2 * (fs[0] + fs[1]) + 2 * cv2 * f0            # two-loop counterterms
                      + ck**2 * (fss[0] + fss[1] + fss[2])             # kinetic x kinetic
                      - 2 * cv * ck * (fs[0] + fs[1])                  # kinetic x vertex (2 vertices)
                      + cv**2 * f0)                                    # vertex x vertex
                X2, X1 = tr(X2, 0), tr(X1, 0)
            bare = sp.expand(scale(X3, 3) + scale(X2, 2) + scale(X1, 1))
            print("==", sch, cname)
            for nm, X in (("X3", X3), ("X2", X2), ("X1", X1)):
                print("  %s poles [1/ep^3, 1/ep^2, 1/ep]:" % nm, [sp.factor(sp.expand(X).coeff(ep, n)) for n in (-3, -2, -1)])
            for n in (-3, -2, -1):
                c = bare.coeff(ep, n)
                print("  1/ep^%d: L-dependent part" % (-n), sp.factor(c - c.subs(L, 0)), "; local", sp.factor(c.subs(L, 0)),
                      "; xi=1:", sp.nsimplify(c.subs({L: 0, xi: 1})))
            f = bare.coeff(ep, 0)
            print("  logs [L^1, L^2, L^3]:", [sp.factor(f.coeff(L, k)) for k in (1, 2, 3)])
            fin[(sch, comp)] = sp.expand(f.subs(L, 0))
            print("  constant:", sp.collect(fin[(sch, comp)], xi))
            if sch == "BMHV" and comp == 0:
                pl = [bare.coeff(ep, n).subs(L, 0) for n in (-2, -1)]
                print("  CHECK local poles vs referee (six.out):  1/ep^2 + xi(xi+3)/54 =", sp.simplify(pl[0] + xi * (xi + 3) / 54),
                      ";  1/ep - (70xi^2+352xi+2103)/1620 =", sp.simplify(pl[1] - (70 * xi**2 + 352 * xi + 2103) / sp.Integer(1620)))
    z3, z5 = sp.symbols("z3 z5")
    zA = sp.expand(fin[("BMHV", 0)] - fin[("BMHV", 1)] - fin[("NDR", 0)])
    ref = (xi**2 * (R(192323, 1360800) - R(337, 3150) * z3) - xi * (R(55123, 680400) + R(377, 1575) * z3)
           - R(7765333, 1360800) - R(1541, 3150) * z3)
    print("== z_A^(3)[T6] = T_B(transverse const) - (longitudinal const) - T_N =", sp.collect(zA, xi))
    print("   minus the referee's value (six.out):", sp.simplify(zA - ref))
    print("   NDR constant t30[T6] =", fin[("NDR", 0)], "  (QED: -143/9 - 148 z3/3 + 80 z5)")
    print("   NDR longitudinal constant (must vanish):", fin[("NDR", 1)])
    print("   xi=1 cross-check with 2312.11291 (T6): -poles = B^{3,inv}/ep^2 + (A^{3,inv}+Abar^{3,break})/ep = 2/27, -505/324;"
          " longitudinal pole -1/60; F^{3,break} = -(35242+8448 z3)/21600:  longitudinal const at xi=1 =",
          sp.nsimplify(fin[("BMHV", 1)].subs(xi, 1)))
