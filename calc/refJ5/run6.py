"""Referee J5: TrY^6 part of the three-loop transverse photon, general xi, BMHV and NDR.
python3 -I run6.py NDR|BMHV|sum"""
import sys, os, json, sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eng, eng6
from eng import ep, cc
xi, L = sp.symbols('xi L'); R = sp.Rational

def tr(x, n=0):
    x = sp.expand(x)
    return sum(x.coeff(ep, k) * ep**k for k in range(-6, n + 1))
def scale(x, j, n=0):
    return tr(sp.expand(x * sum((-j * ep * L)**k / sp.factorial(k) for k in range(0, 7))), n)
def tox(e):
    return sp.expand(sp.expand(e).subs(cc, 1 - xi))

O3, O2 = eng6.orderings(2), eng6.orderings(1)
what = sys.argv[1]
assert len(O3) == 15 and len(O2) == 3
def pieces(sch, verbose=False):
    out = {}
    out["G3"] = [eng6.run("t6_%s_g%d" % (sch, i), sch, s) for i, s in enumerate(O3)]
    if verbose: print("genuine done", flush=True)
    if sch == "BMHV":
        out["G2"] = [eng6.run("t6_%s_h%d" % (sch, i), sch, s) for i, s in enumerate(O2)]
        out["G2s"] = [[eng6.run("t6_%s_h%d_s%d" % (sch, i, k), sch, s, ins=(k,)) for k in (1, 2, 3, 4)] for i, s in enumerate(O2)]
        o1 = ["E1", "E2"]
        out["F0"] = eng6.run("t6_o1", sch, o1)
        out["Fs"] = [eng6.run("t6_o1_s%d" % k, sch, o1, ins=(k,)) for k in (1, 2)]
        out["Fss"] = [eng6.run("t6_o1_s11", sch, o1, ins=(1, 1)), eng6.run("t6_o1_s22", sch, o1, ins=(2, 2)), eng6.run("t6_o1_s12", sch, o1, ins=(1, 2))]
    return out
if what in ("NDR", "BMHV"):
    pieces(what, True); sys.exit(0)
for sch in ("NDR", "BMHV"):
    P = pieces(sch)
    res = {}
    for comp in (0, 1):                      # 0: transverse F_T, 1: longitudinal Q.Pi.Q
        X3 = tox(tr(sum(g[comp] for g in P["G3"]), 0))
        if sch == "BMHV":
            cv = -xi / ep; ck = cv + (5 + xi) / 6
            cv2 = xi**2 / (2 * ep**2) + (9 * (1 + xi) - xi**2) / (12 * ep)                       # Y^4, 2312.11291 Ssct_2-Loop
            ck2 = cv2 - xi * (17 + 3 * xi) / (24 * ep) - (3 * xi**2 + 519 * xi + 4558) / sp.Integer(1440)
            X2 = sum(-ck * sum(g[comp] for g in P["G2s"][i]) + 4 * cv * P["G2"][i][comp] for i in range(3))
            X1 = (-ck2 * (P["Fs"][0][comp] + P["Fs"][1][comp]) + 2 * cv2 * P["F0"][comp]
                  + ck**2 * sum(f[comp] for f in P["Fss"]) - 2 * cv * ck * (P["Fs"][0][comp] + P["Fs"][1][comp]) + cv**2 * P["F0"][comp])
            X2, X1 = tox(tr(X2, 0)), tox(tr(X1, 0))
        else:
            X2 = X1 = sp.Integer(0)
        bare = sp.expand(scale(X3, 3) + scale(X2, 2) + scale(X1, 1))
        print("==", sch, "transverse" if comp == 0 else "longitudinal Q.Pi.Q")
        for nm, X in (("X3", X3), ("X2", X2), ("X1", X1)):
            print("  %s poles:" % nm, [sp.factor(sp.expand(X).coeff(ep, n)) for n in (-3, -2, -1)])
        for n in (-3, -2, -1):
            c = bare.coeff(ep, n)
            print("  1/ep^%d: L-dependent part" % (-n), sp.factor(c - c.subs(L, 0)), "; local", sp.factor(c.subs(L, 0)), "; xi=1:", sp.nsimplify(c.subs({L: 0, xi: 1})))
        fin = bare.coeff(ep, 0)
        print("  logs L^1, L^2, L^3:", [sp.factor(fin.coeff(L, k)) for k in (1, 2, 3)])
        print("  constant:", sp.collect(sp.expand(fin.subs(L, 0)), xi), "; xi=1:", sp.nsimplify(sp.expand(fin.subs({L: 0, xi: 1}))))
print("2312.11291 (xi=1, TrY^6): T_ct = B/ep^2 + (A + Abar)/ep =", R(12, 162), ",", R(-2552, 1620) + R(18, 1080), "; Abar =", R(18, 1080), "; F = -(35242 + 8448 z3)/21600")
