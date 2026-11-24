"""refL4: assemble the two-loop vertex / self-energy, tests, remainders, K.  python3 analysis_vertex.py [ymbar]"""
import sys
import os
import pickle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp
from build import ep, xi, L
from expand import z2, z3

R = sp.Rational
X, E = xi, ep
tag = "_ymbar" if len(sys.argv) > 1 and sys.argv[1] == "ymbar" else ""
D = {s: pickle.load(open(os.path.join(HERE, "vertex_%s%s.pkl" % (s, tag)), "rb")) for s in "NB"}
NFAIL = [0]


def check(lab, cond):
    print("  [%s] %s" % ("PASS" if cond else "FAIL", lab))
    if not cond:
        NFAIL[0] += 1


def pc(x, n):
    return sp.expand(sp.expand(x).coeff(E, -n))


def fin(x):
    return sp.expand(sp.expand(x).coeff(E, 0)) if sp.expand(x).has(E) else sp.expand(x)


def fin0(x):
    x = sp.expand(x)
    return sp.expand(x - sum(t for t in sp.Add.make_args(x) if t.has(E)))


def local(x):
    x = sp.expand(x)
    return not x.has(L) and not x.has(z3) and not x.has(z2)


cols = ("C2^2", "C2CA", "CA^2")
tot = {}
for s in "NB":
    se = {c: sp.expand(sum(d.get(c, 0) for d in D[s]["se"].values())) for c in cols}
    vA = {c: sp.expand(sum(d[c][0] for d in D[s]["v"].values() if c in d)) for c in cols}
    vB = {c: sp.expand(sum(d[c][1] for d in D[s]["v"].values() if c in d)) for c in cols}
    s1 = D[s]["se1"]["SE1"]["C2"]
    a1 = {c: sp.expand(sum(d[c][0] for d in D[s]["v1"].values() if c in d)) for c in ("C2", "CA")}
    b1 = {c: sp.expand(sum(d[c][1] for d in D[s]["v1"].values() if c in d)) for c in ("C2", "CA")}
    tot[s] = dict(se=se, vA=vA, vB=vB, s1=s1, a1=a1, b1=b1)
    for c in cols:
        print(s, "SE", c, sp.collect(se[c], [E, L], sp.factor))
        print(s, "VA", c, sp.collect(vA[c], [E, L], sp.factor))
        print(s, "VB", c, sp.collect(vB[c], [E, L], sp.factor))
N, B = tot["N"], tot["B"]
print("=== NDR tests")
check("SE C2^2 NDR = Chetyrkin-Retey/trackL2 value",
      sp.expand(N["se"]["C2^2"] - (L ** 2 * X ** 2 / 2 - L * (2 * X ** 2 - 3) / 2 - R(5, 8) - R(3, 4) / E - X ** 2 / (2 * E ** 2))) == 0)
check("SE CA^2 = 0 both schemes", N["se"]["CA^2"] == 0 and B["se"]["CA^2"] == 0)
check("Ward identity C2^2 NDR: A = s, B = 2 ds/dL", sp.expand(N["vA"]["C2^2"] - N["se"]["C2^2"]) == 0
      and sp.expand(N["vB"]["C2^2"] - 2 * sp.diff(N["se"]["C2^2"], L)) == 0)
xl = 1 - X
g12 = {"C2^2": R(-3, 2), "C2CA": R(17, 2) - R(5, 2) * xl + xl ** 2 / 4, "CA^2": R(67, 24) - R(15, 16) * xl + xl ** 2 / 8}
for c in cols:
    check("NDR vertex single pole %s = gamma_1^(2)/2 (Larin-Vermaseren hep-ph/9302208)" % c,
          sp.expand(pc(N["vA"][c], 1) - g12[c] / 2) == 0)
C2s, CAs = sp.symbols("C2 CA")
z11 = -(C2s * X + CAs * (3 + X) / 4)
b0, g3 = R(11, 3) * CAs, CAs * (-R(13, 6) + X / 2)
zz = sp.expand((z11 ** 2 - b0 * z11 - g3 * X * sp.diff(z11, X)) / 2)
pred = {"C2^2": -zz.coeff(C2s, 2), "C2CA": -zz.coeff(C2s, 1).coeff(CAs, 1), "CA^2": -zz.coeff(CAs, 2)}
for c in cols:
    check("NDR vertex double pole %s = RG %s" % (c, sp.factor(pred[c])), sp.expand(pc(N["vA"][c], 2) - pred[c]) == 0)
check("NDR vertex B structure finite", all(not N["vB"][c].has(E) for c in cols))
print("=== BMHV poles at xi = 1 vs KS 2504.06080 eq. (4.10)")
ks = {"C2^2": -R(1, 2) / E ** 2 - R(17, 12) / E, "C2CA": -2 / E ** 2 + R(10, 9) / E, "CA^2": -R(17, 8) / E ** 2 + R(67, 48) / E}
for c in cols:
    bp = sp.expand((B["vA"][c] - fin0(B["vA"][c])).subs(X, 1))
    print("   ", c, bp)
    check("BMHV vertex poles %s at xi=1 = %s" % (c, ks[c]), sp.expand(bp - ks[c]) == 0)
print("=== remainders")
z1 = (7 + 5 * X) / 6
fA1 = {c: fin0(N["a1"][c]) for c in ("C2", "CA")}
fB1 = {c: fin0(N["b1"][c]) for c in ("C2", "CA")}
fS1 = fin0(N["s1"])
check("one loop: BMHV-NDR vertex C2 = z1, CA = 0; SE + (5+xi)/6 = z1",
      sp.expand(fin0(B["a1"]["C2"] - N["a1"]["C2"]) - z1) == 0 and sp.expand(B["a1"]["CA"] - N["a1"]["CA"]) == 0
      and sp.expand(fin0(B["s1"] - N["s1"]) + (5 + X) / 6 - z1) == 0)
comp = {"C2^2": (z1 * fA1["C2"], z1 * fB1["C2"], z1 * fS1), "C2CA": (z1 * fA1["CA"], z1 * fB1["CA"], 0), "CA^2": (0, 0, 0)}
half = {"C2^2": z1 ** 2 / 2, "C2CA": 0, "CA^2": 0}
DV, DS = {}, {}
for c in cols:
    rA = sp.expand(B["vA"][c] - N["vA"][c] - comp[c][0])
    rB = sp.expand(B["vB"][c] - N["vB"][c] - comp[c][1])
    rS = sp.expand(B["se"][c] - N["se"][c] - comp[c][2])
    check("%s vertex A remainder local" % c, local(rA))
    check("%s vertex B remainder = 0" % c, rB == 0)
    check("%s SE remainder local" % c, local(rS))
    DV[c] = sp.factor(fin0(rA) - half[c])
    DS[c] = sp.factor(fin0(rS) - half[c])
    print("  %s: Delta_psiGpsi = %s ; Delta_psipsi = %s ; BMHV-NDR poles: vertex %s, SE %s"
          % (c, DV[c], DS[c], sp.factor(rA - fin0(rA)), sp.factor(rS - fin0(rS))))
K = {c: sp.factor(sp.expand(DS[c] - DV[c])) for c in cols}
claim = {"C2^2": (3 * X ** 2 + 519 * X + 4558) / R(1440), "C2CA": -(381 * X ** 2 + 9963 * X + 84136) / R(17280),
         "CA^2": (73 * X ** 2 + 994 * X + 8853) / R(7680)}
claimDV = {"C2^2": -(127 * X ** 2 + 626 * X + 14767) / R(2880), "C2CA": (30073 + 4545 * X - 42 * X ** 2) / R(3456),
           "CA^2": -(73 * X ** 2 + 994 * X + 8853) / R(7680)}
claimDS = {"C2^2": -(121 * X ** 2 - 412 * X + 5651) / R(2880), "C2CA": (66229 + 12762 * X - 591 * X ** 2) / R(17280), "CA^2": 0}
for c in cols:
    print("  K[%s] = %s ; xi=0: %s ; xi=1: %s ; xi=2: %s" % (c, K[c], K[c].subs(X, 0), K[c].subs(X, 1), K[c].subs(X, 2)))
    check("Delta_psiGpsi[%s] = trackL4 value" % c, sp.expand(DV[c] - claimDV[c]) == 0)
    check("Delta_psipsi[%s] = trackL4/L2 value" % c, sp.expand(DS[c] - claimDS[c]) == 0)
    check("K[%s] = trackL4 claim %s" % (c, claim[c]), sp.expand(K[c] - claim[c]) == 0)
print("FAILED:", NFAIL[0])
pickle.dump(dict(K=K, DV=DV, DS=DS), open(os.path.join(HERE, "Kres%s.pkl" % tag), "wb"))
