"""Track L5, task 2: analysis of kin2.pkl.  Remainders after conversion in both kinematics, kappa, K[C2 S2], K[C_A S2].
Run: python3 -I analysis_kin2.py"""
import os, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
xi, L, ep, z3, z2 = sp.symbols("xi L ep z3 z2")
R = sp.Rational
loc = {"xi": xi, "L": L, "ep": ep, "z3": z3, "z2": z2}
raw = pickle.load(open(os.path.join(HERE, "kin2.pkl"), "rb"))
S = lambda s: sp.sympify(s, locals=loc)
res = {k: (S(v) if not isinstance(v, dict) else {c: tuple(S(x) for x in t) for c, t in v.items()}) for k, v in raw.items()}
out = open(os.path.join(HERE, "analysis_kin2.out"), "w")
OK = []


def pr(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.write(s + "\n")


def check(label, cond):
    OK.append((label, bool(cond)))
    pr("  [%s] %s" % ("PASS" if cond else "FAIL", label))


c0 = lambda e: sp.expand(sp.expand(e).coeff(ep, 0))
poles = lambda e: sp.expand(sp.expand(e) - c0(e).subs(ep, 0) - sum(sp.expand(e).coeff(ep, k) * ep ** k for k in range(1, 4)))
pol = lambda e: sp.expand(sum(sp.expand(e).coeff(ep, -k) * ep ** (-k) for k in (1, 2, 3)))
comp = lambda F1: sp.expand(R(5, 6) * (-F1 + xi * sp.diff(F1, xi)))          # (2 z_g + z_xi xi d_xi) F, units S2
nolog = lambda e: all(sp.expand(e).coeff(L, k) == 0 for k in (1, 2, 3)) and not sp.expand(e).has(z3) and not sp.expand(e).has(z2) and not sp.expand(e).has(sp.pi)
z1 = (7 + 5 * xi) / 6

# ------------------------------------------------------------------ ghost sector
pr("=== ghost sector, C_A S2 (units a^2 C_A S2, ratio to tree)")
D = {}
for kin in (1, 2):
    F1G = c0(res[("gh1", "A", kin)] + res[("gh1", "B", kin)])
    F1Z = c0(res[("gh1", "Z", kin)])
    GN = res[("gh2", "A", kin, False)] + res[("gh2", "B", kin, False)]
    GB = res[("gh2", "A", kin, True)] + res[("gh2", "B", kin, True)]
    ZN, ZB = res[("gh2", "Z", kin, False)], res[("gh2", "Z", kin, True)]
    pr(" kin %d: one-loop NDR cbarGc %s ; zetacc %s" % (kin, sp.collect(sp.expand(res[("gh1", "A", kin)] + res[("gh1", "B", kin)]), [ep, L]),
                                                     sp.collect(res[("gh1", "Z", kin)], [ep, L])))
    check("kin %d: one-loop NDR poles cbarGc = zetacc = xi/(2 eps)" % kin,
          sp.expand(pol(res[("gh1", "A", kin)] + res[("gh1", "B", kin)]) - xi / (2 * ep)) == 0 and sp.expand(pol(res[("gh1", "Z", kin)]) - xi / (2 * ep)) == 0)
    for nm, N_, B_ in (("cbarGc", GN, GB), ("zetacc", ZN, ZB)):
        pr("   %s NDR  %s" % (nm, sp.collect(N_, [ep, L], sp.factor)))
        pr("   %s BMHV %s" % (nm, sp.collect(B_, [ep, L], sp.factor)))
    cG, cZ = comp(F1G), comp(F1Z)
    rG = sp.expand(c0(GB) - c0(GN) - cG)
    rZ = sp.expand(c0(ZB) - c0(ZN) - cZ)
    check("kin %d: remainders free of L, zeta3, pi^2 (compositions %s, %s)" % (kin, cG, cZ), nolog(rG) and nolog(rZ))
    D[kin] = dict(G=sp.factor(rG), Z=sp.factor(rZ), pG=sp.factor(pol(GB)), pZ=sp.factor(pol(ZB)), pGN=pol(GN), pZN=pol(ZN))
    pr("   Delta_cbarGc = %s ; Delta_zetacc = %s ; kappa = Delta_cbarGc - Delta_zetacc = %s" % (D[kin]["G"], D[kin]["Z"], sp.factor(rG - rZ)))
    pr("   BMHV poles: cbarGc %s ; zetacc %s ; NDR poles %s, %s" % (D[kin]["pG"], D[kin]["pZ"], D[kin]["pGN"], D[kin]["pZN"]))
check("Delta_cbarGc kin1 = trackL3/refL3 xi(81-41xi)/1152", sp.expand(D[1]["G"] - xi * (81 - 41 * xi) / 1152) == 0)
check("Delta_zetacc kin1 = trackL3/refL3 -5xi^2/108", sp.expand(D[1]["Z"] + 5 * xi ** 2 / 108) == 0)
check("Delta_cbarGc kin2 = kin1", sp.expand(D[2]["G"] - D[1]["G"]) == 0)
check("Delta_zetacc kin2 = kin1", sp.expand(D[2]["Z"] - D[1]["Z"]) == 0)
kap2 = sp.factor(D[2]["G"] - D[2]["Z"])
check("kappa from kin2 alone = xi(37xi+243)/3456", sp.expand(kap2 - xi * (37 * xi + 243) / 3456) == 0)
check("BMHV and NDR poles identical in the two kinematics", all(sp.expand(D[1][k] - D[2][k]) == 0 for k in ("pG", "pZ", "pGN", "pZN")))
# compare the kin2 functions with trackL3/ghostsector.out (cGc_q0, zcc_q0), the single-code numbers
GN2 = sp.expand(res[("gh2", "A", 2, False)] + res[("gh2", "B", 2, False)])
GB2 = sp.expand(res[("gh2", "A", 2, True)] + res[("gh2", "B", 2, True)])
t3 = {"GN": L / 2 - R(29, 24), "GB": L / 2 - (41 * xi ** 2 - 81 * xi + 2112) / R(1152) + xi * (5 * xi - 9) / (96 * ep),
      "ZN": L / 2 - R(5, 6), "ZB": L / 2 - 5 * (2 * xi ** 2 + 63) / R(216) + xi ** 2 / (18 * ep)}
check("kin2 cbarGc NDR, BMHV = trackL3 cGc_q0 (full functions, other engine)", sp.expand(GN2 - t3["GN"]) == 0 and sp.expand(GB2 - t3["GB"]) == 0)
check("kin2 zetacc NDR, BMHV = trackL3 zcc_q0 (full functions, other engine)",
      sp.expand(res[("gh2", "Z", 2, False)] - t3["ZN"]) == 0 and sp.expand(res[("gh2", "Z", 2, True)] - t3["ZB"]) == 0)

# ------------------------------------------------------------------ fermion-gluon vertex
pr("=== fermion-gluon vertex, S2 parts (A gammabar^mu + B p^mu pslash/p^2; units a^2 x colour)")
DV = {}
for kin in (1, 2):
    one = {s: res[("fv1", kin, s == "B")] for s in "NB"}
    pr(" kin %d one loop NDR: C2 A = %s, B = %s ; CA A = %s, B = %s" % (kin, sp.collect(one["N"]["C2"][0], [ep, L]), sp.collect(one["N"]["C2"][1], [ep, L]),
                                                                       sp.collect(one["N"]["CA"][0], [ep, L]), sp.collect(one["N"]["CA"][1], [ep, L])))
    d1 = {c: tuple(sp.expand(c0(one["B"][c][j]) - c0(one["N"][c][j])) for j in (0, 1)) for c in ("C2", "CA")}
    check("kin %d: one-loop BMHV - NDR (finite) = z_psi on A[C2], 0 on A[CA], B[C2], B[CA]" % kin,
          sp.expand(d1["C2"][0] - z1) == 0 and d1["C2"][1] == 0 and d1["CA"][0] == 0 and d1["CA"][1] == 0)
    check("kin %d: one-loop NDR poles xi C2 + (3+xi)/4 C_A on A, none on B" % kin,
          sp.expand(pol(one["N"]["C2"][0]) - xi / ep) == 0 and sp.expand(pol(one["N"]["CA"][0]) - (3 + xi) / (4 * ep)) == 0
          and pol(one["N"]["C2"][1]) == 0 and pol(one["N"]["CA"][1]) == 0)
    N2, B2 = res[("fv2", kin, False)], res[("fv2", kin, True)]
    DV[kin] = {}
    for cs, c1 in (("C2S2", "C2"), ("CAS2", "CA")):
        F1A, F1B = c0(one["N"][c1][0]), c0(one["N"][c1][1])
        rA = sp.expand(c0(B2[cs][0]) - c0(N2[cs][0]) - comp(F1A))
        rB = sp.expand(c0(B2[cs][1]) - c0(N2[cs][1]) - comp(F1B))
        pr("   %s NDR  A = %s ; B = %s" % (cs, sp.collect(N2[cs][0], [ep, L], sp.factor), sp.collect(N2[cs][1], [ep, L], sp.factor)))
        pr("   %s BMHV A = %s ; B = %s" % (cs, sp.collect(B2[cs][0], [ep, L], sp.factor), sp.collect(B2[cs][1], [ep, L], sp.factor)))
        pr("   %s composition A: %s ; B: %s" % (cs, comp(F1A), comp(F1B)))
        check("kin %d %s: A remainder free of L, zeta3, pi^2; B remainder = 0" % (kin, cs), nolog(rA) and rB == 0)
        DV[kin][cs] = dict(A=sp.factor(rA), pB=sp.factor(pol(B2[cs][0])), pN=sp.factor(pol(N2[cs][0])))
        pr("   %s Delta_psiGpsi = %s ; BMHV poles %s ; NDR poles %s" % (cs, DV[kin][cs]["A"], DV[kin][cs]["pB"], DV[kin][cs]["pN"]))
check("Delta_psiGpsi[C2S2] kin1 = L3/refL3 -(552xi^2+471xi+17977)/10800", sp.expand(DV[1]["C2S2"]["A"] + (552 * xi ** 2 + 471 * xi + 17977) / R(10800)) == 0)
check("Delta_psiGpsi[CAS2] kin1 = L3/refL3 -(2019xi^2-5363xi+28144)/86400", sp.expand(DV[1]["CAS2"]["A"] + (2019 * xi ** 2 - 5363 * xi + 28144) / R(86400)) == 0)
for cs in ("C2S2", "CAS2"):
    check("Delta_psiGpsi[%s] kin2 = kin1" % cs, sp.expand(DV[2][cs]["A"] - DV[1][cs]["A"]) == 0)
    check("%s vertex poles (BMHV and NDR) identical in the two kinematics" % cs,
          sp.expand(DV[2][cs]["pB"] - DV[1][cs]["pB"]) == 0 and sp.expand(DV[2][cs]["pN"] - DV[1][cs]["pN"]) == 0)

# ------------------------------------------------------------------ K from the second kinematics only
pr("=== K from the second kinematics (cbar(p)G(0)c(p) for z_g + z_G/2, psibar(p)G(p)psi(0) for the vertex)")
Dpsipsi = -(2679 * xi ** 2 + 1792 * xi + 55129) / R(43200)        # two-code (trackL2, refL2)
Dcc = (1775 - 63 * xi ** 2) / R(3456)                              # two-code (trackL3, refL3)
K2 = sp.factor(sp.expand(Dpsipsi - DV[2]["C2S2"]["A"]))
KA = sp.factor(sp.expand(0 - DV[2]["CAS2"]["A"] + D[2]["G"] - Dcc))
pr("   K[C2S2] = %s (xi=1: %s) ; K[CAS2] = %s (xi=1: %s) ; kappa = %s (xi=1: %s)" % (K2, K2.subs(xi, 1), KA, KA.subs(xi, 1), kap2, kap2.subs(xi, 1)))
check("K[C2S2] (kin2) = (16779+92xi-471xi^2)/43200", sp.expand(K2 - (16779 + 92 * xi - 471 * xi ** 2) / R(43200)) == 0)
check("K[CAS2] (kin2) = (519xi^2+712xi-16231)/86400", sp.expand(KA - (519 * xi ** 2 + 712 * xi - 16231) / R(86400)) == 0)
pr("=== summary: %d checks, %d failed" % (len(OK), sum(1 for _, o in OK if not o)))
for l, o in OK:
    if not o:
        pr("   FAILED:", l)
