"""
Referee: counterterm graphs for K3[TrY^7] (X2, X1) at general xi, own pipeline (mypipe), own
insertion bookkeeping.  Kinetic insertion on segment s = x(-c) qb_s^2/q_s^2, vertex = x c.
  X2 = 5 c_v D2 - c_k Jb2,        Jb2 = sum_s D2[qb_s^2/q_s^2]  (5 segments)
  X1 = 3 c_v^2 K - 3 c_v c_k Kb + c_k^2 (sum_{a<b} K[ab] + sum_a K[aa]) - c4_k Kb + 3 c4_v K
Counterterms transcribed from 2312.11291 Eqs. (Ssct_1-Loop),(Sfct_1-Loop),(Ssct_2-Loop),(Sfct_2-Loop).
Also prints the TrY^5 TrY^2 X1 = 3 c'_v K - c'_k Kb.
"""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mypipe as M, sympy as sp
ep, xi = M.ep, M.xi
C = sp.Rational(1, 6)
def blob(L, inslist, parts, tag):
    tot = {p: 0 for p in parts}
    for i, s in enumerate(M.diagrams(L)):
        for j, ins in enumerate(inslist(len(s))):
            r = M.run(L, s, "%s_%d_%d" % (tag, i, j), 3, parts, ins=ins)
            for k, v in r.items(): tot[k] += v
    return {k: sp.expand(C * v) for k, v in tot.items()}
none = lambda n: [()]
single = lambda n: [(s,) for s in range(1, n + 1)]
pairs = lambda n: list(itertools.combinations(range(1, n + 1), 2))
dbl = lambda n: [(s, s) for s in range(1, n + 1)]
K = blob(1, none, [()], "K")[()]
Kb = blob(1, single, [()], "Kb")[()]
Kab = blob(1, pairs, [()], "Kab")[()]
Kaa = blob(1, dbl, [()], "Kaa")[()]
D = blob(2, none, [("F",), ("G",)], "D")
Jb = blob(2, single, [("F",), ("G",)], "Jb")
D2 = D[("F",)] + (1 - xi) * D[("G",)]
Jb2 = Jb[("F",)] + (1 - xi) * Jb[("G",)]
for nm, v in (("K", K), ("Kb", Kb), ("Kab", Kab), ("Kaa", Kaa), ("D2", D2), ("Jb2", Jb2)):
    print(nm, "=", sp.collect(v, [ep, xi]))
cv = -xi / ep
ck = cv + (5 + xi) / 6
c4v = xi**2 / (2 * ep**2) + (9 * (1 + xi) - xi**2) / (12 * ep)
c4k = c4v - xi * (17 + 3 * xi) / (24 * ep) - (3 * xi**2 + 519 * xi + 4558) / sp.Integer(1440)
tr = lambda x: sp.expand(sp.series(sp.expand(x), ep, 0, 1).removeO())
X2 = tr(5 * cv * D2 - ck * Jb2)
X1 = tr(3 * cv**2 * K - 3 * cv * ck * Kb + ck**2 * (Kab + Kaa) - c4k * Kb + 3 * c4v * K)
res = {}
for nm, X in (("X2", X2), ("X1", X1)):
    print("TrY^7", nm, ": poles", [sp.factor(X.coeff(ep, n)) for n in (-3, -2, -1)], " e^0:", sp.collect(X.coeff(ep, 0), xi))
    res[nm] = str(X)
# TrY^5 TrY^2 two-loop fermion counterterm in the triangle
cpv = -(24 * xi**2 - 3 * xi - 1) / (180 * ep)
cpk = cpv + (153 + 4 * xi + 3 * xi**2) / (720 * ep) + (471 * xi**2 - 92 * xi + 1221) / sp.Integer(43200)
Y1 = tr(3 * cpv * K - cpk * Kb)
print("TrY^5TrY^2 X1 : poles", [sp.factor(Y1.coeff(ep, n)) for n in (-3, -2, -1)], " e^0:", sp.collect(Y1.coeff(ep, 0), xi))
res["Y1"] = str(Y1)
json.dump(res, open(os.path.join(M.WORK, "ct_results.json"), "w"))
