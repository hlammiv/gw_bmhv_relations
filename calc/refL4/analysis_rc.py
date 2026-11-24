"""refL4: Rbar c psi tests, remainders and B in two kinematics."""
import sys
import os
import pickle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp
from build import ep, xi, L, colour_coeffs, build
from expand import z2, z3
from diagrams import rc_set

R = sp.Rational
X, E = xi, ep
res = pickle.load(open(os.path.join(HERE, "rc.pkl"), "rb"))
NF = [0]


def check(lab, c):
    print("  [%s] %s" % ("PASS" if c else "FAIL", lab))
    NF[0] += 0 if c else 1


def fin0(x):
    x = sp.expand(x)
    return sp.expand(x - sum(t for t in sp.Add.make_args(x) if t.has(E)))


def poles(x):
    return sp.expand(sp.expand(x) - fin0(x))


def local(x):
    x = sp.expand(x)
    return not (x.has(L) or x.has(z2) or x.has(z3))


# colour of the crossed ghost-fermion graph
one, two = rc_set(1)
dc = [g for g in two if g.name == "dc"][0]
print("dc colour coefficients (C2^2, C2CA, CA^2):", colour_coeffs(build(dc, None, "RC", False)[0][1], 2))
cols = ("C2CA", "CA^2")
T = {}
for (kin, sc), r in res.items():
    t = {c: sp.expand(sum(v.get(c, 0) for v in r["per"].values())) for c in cols + ("C2^2",)}
    t["CAS2"] = r["CAS2"]
    t["one"] = r["one"]["CA"]
    T[(kin, sc)] = t
    print("kin %d %s one loop: %s" % (kin, sc, sp.collect(t["one"], [E, L])))
    for c in cols + ("CAS2",):
        print("kin %d %s %s: %s" % (kin, sc, c, sp.collect(t[c], [E, L], sp.factor)))
CA = sp.Symbol("CA")
zR = -X * CA / 2
b0, g3 = R(11, 3) * CA, CA * (-R(13, 6) + X / 2)
zz = sp.expand((zR ** 2 - b0 * zR - g3 * X * sp.diff(zR, X)) / 2)
for kin in (1, 2):
    N, B = T[(kin, "N")], T[(kin, "B")]
    print("=== kinematics", kin)
    check("no C2^2", N["C2^2"] == 0 and B["C2^2"] == 0)
    check("one loop BMHV - NDR = xi/4 (cancelled by BM's finite -xi C_A/4)", sp.expand(B["one"] - N["one"] - X / 4) == 0)
    check("NDR one-loop pole xi/2", sp.expand(N["one"].coeff(E, -1) - X / 2) == 0)
    check("NDR C2CA, CAS2: no pole", poles(N["C2CA"]) == 0 and poles(N["CAS2"]) == 0)
    check("NDR CA^2 single pole xi(xi+5)/16 (Chetyrkin)", sp.expand(N["CA^2"].coeff(E, -1) - X * (X + 5) / 16) == 0)
    check("NDR CA^2 double pole = RG", sp.expand(N["CA^2"].coeff(E, -2) + zz.coeff(CA, 2)) == 0)
    ks = {"CA^2": -R(5, 8) / E ** 2, "C2CA": -R(1, 6) / E, "CAS2": R(1, 18) / E}
    for c in ks:
        check("BMHV poles %s at xi=1 = KS (4.6) %s" % (c, ks[c]), sp.expand(poles(B[c]).subs(X, 1) - ks[c]) == 0)
    for c in cols + ("CAS2",):
        r = sp.expand(B[c] - N[c])
        check("%s remainder local" % c, local(r))
print("=== remainders (no composition: Delta^(1) = 0; (2z_g + z_xi xi d_xi) F_N^(1) = 0 since F_N^(1) ~ xi in both kinematics)")
DR = {}
for kin in (1, 2):
    for c in cols + ("CAS2",):
        DR[(kin, c)] = sp.factor(fin0(T[(kin, "B")][c] - T[(kin, "N")][c]))
        print("  kin %d  Delta_Rcpsi[%s] = %s" % (kin, c, DR[(kin, c)]))
    print("  kin %d  BMHV-NDR poles: %s" % (kin, {c: sp.factor(poles(T[(kin, 'B')][c] - T[(kin, 'N')][c])) for c in cols + ('CAS2',)}))
for c in cols + ("CAS2",):
    check("Delta_Rcpsi[%s] identical in the two kinematics" % c, sp.expand(DR[(1, c)] - DR[(2, c)]) == 0)
s_cGc = {"C2CA": 0, "CA^2": 0, "CAS2": X * (81 - 41 * X) / R(1152)}
claimB = {"C2CA": X * (33 - 17 * X) / R(576), "CA^2": X * (27 - 11 * X) / R(384), "CAS2": -X * (3 * X + 277) / R(3456)}
kappa = X * (37 * X + 243) / R(3456)
Bv = {}
for c in cols + ("CAS2",):
    Bv[c] = sp.factor(DR[(1, c)] - s_cGc[c])
    print("  B[%s] = %s ; xi=0,1,2: %s %s %s" % (c, Bv[c], Bv[c].subs(X, 0), Bv[c].subs(X, 1), Bv[c].subs(X, 2)))
    check("B[%s] = trackL4 claim" % c, sp.expand(Bv[c] - claimB[c]) == 0)
check("B[CAS2] + kappa = 17 xi (xi-1)/1728", sp.expand(Bv["CAS2"] + kappa - 17 * X * (X - 1) / 1728) == 0)
check("Delta_Rcpsi[CAS2] - Delta_zetacc = 17 xi(xi-1)/1728", sp.expand(DR[(1, "CAS2")] + 5 * X ** 2 / 108 - 17 * X * (X - 1) / 1728) == 0)
K = pickle.load(open(os.path.join(HERE, "Kres.pkl"), "rb"))["K"]
for c in cols:
    print("  K - B [%s] = %s" % (c, sp.factor(sp.expand(K[c] - Bv[c]))))
print("FAILED:", NF[0])
