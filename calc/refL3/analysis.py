"""refL3: assemble Delta's, kappa, K, conversion table, d_xi z_g from ghost.pkl, fermion.pkl, fvertexCA.pkl; compare."""
import os, pickle, sympy as sp
H = os.path.dirname(os.path.abspath(__file__))
xi, L, ep = sp.symbols("xi L ep")
loc = {"xi": xi, "L": L, "ep": ep}
g = {k: sp.sympify(v, locals=loc) for k, v in pickle.load(open(os.path.join(H, "ghost.pkl"), "rb")).items()}
f = pickle.load(open(os.path.join(H, "fermion.pkl"), "rb"))
f = {s: {k: sp.sympify(v, locals=loc) for k, v in d.items()} for s, d in f.items()}
fv = {k: sp.sympify(v, locals=loc) for k, v in pickle.load(open(os.path.join(H, "fvertexCA.pkl"), "rb")).items()}
R = sp.Rational
out = open(os.path.join(H, "analysis.out"), "w")
def chk(name, mine, claim):
    ok = sp.simplify(sp.expand(mine - claim)) == 0
    s = "%-48s %-11s mine %s ; claimed %s" % (name, "CONFIRMED" if ok else "DISAGREES", sp.factor(mine), sp.factor(claim))
    print(s); out.write(s + "\n")
c0 = lambda e: sp.expand(e).coeff(ep, 0)
comp = lambda F1: sp.expand(R(5, 6) * (-F1 + xi * sp.diff(F1, xi)))
F1 = {nm: c0(g[(nm, 1)]) for nm in ("SE", "Z", "A", "B")}
D_cc = sp.expand(c0(g[("SE", "B")]) - c0(g[("SE", "N")]) - comp(F1["SE"]))
D_Z = sp.expand(c0(g[("Z", "B")]) - c0(g[("Z", "N")]) - comp(F1["Z"]))
D_G = sp.expand(c0(g[("A", "B")] + g[("B", "B")]) - c0(g[("A", "N")] + g[("B", "N")]) - comp(F1["A"] + F1["B"]))
chk("Delta_cbarc [C_A S_2]", D_cc, (1775 - 63 * xi**2) / sp.Integer(3456))
chk("Delta_cbarGc [C_A S_2]", D_G, xi * (81 - 41 * xi) / sp.Integer(1152))
chk("Delta_zetacc [C_A S_2]", D_Z, -5 * xi**2 / sp.Integer(108))
kap = sp.expand(D_G - D_Z)
chk("kappa(xi)", kap, xi * (37 * xi + 243) / sp.Integer(3456))
chk("kappa(1) = L/KS 35/432", kap.subs(xi, 1), R(35, 432))
chk("BMHV pole cbarGc at xi=1 (KS: -1/24)", sp.expand(g[("A", "B")] + g[("B", "B")]).coeff(ep, -1).subs(xi, 1), R(-1, 24))
chk("BMHV pole zetacc at xi=1 (KS: +1/18)", sp.expand(g[("Z", "B")]).coeff(ep, -1).subs(xi, 1), R(1, 18))
zgG = sp.expand(D_G - D_cc)
chk("z_g + z_G/2 [C_A S_2]", zgG, -(60 * xi**2 - 243 * xi + 1775) / sp.Integer(3456))
d = {k: sp.expand(c0(f["B"][k]) - c0(f["N"][k])) for k in f["N"]}
chk("Delta_psipsi [C2 S2]", d["se"], -(2679 * xi**2 + 1792 * xi + 55129) / sp.Integer(43200))
chk("Delta_psiGpsi [C2 S2]", d["vA"], -(552 * xi**2 + 471 * xi + 17977) / sp.Integer(10800))
chk("p^mu pslash part of vertex remainder [C2 S2]", d["vB"], 0)
K2 = sp.expand(d["se"] - d["vA"])
chk("K[C2 S2]", K2, (16779 + 92 * xi - 471 * xi**2) / sp.Integer(43200))
chk("K[C2 S2](1) = 41/108", K2.subs(xi, 1), R(41, 108))
KA = sp.expand(-fv["dA"] + zgG)
chk("Delta_psiGpsi [C_A S_2]", fv["dA"], -(2019 * xi**2 - 5363 * xi + 28144) / sp.Integer(86400))
chk("K[C_A S_2]", KA, (519 * xi**2 + 712 * xi - 16231) / sp.Integer(86400))
chk("K[C_A S_2](1) = -25/144", KA.subs(xi, 1), R(-25, 144))
chk("NDR gluon T [C2 S2] xi-independent", sp.diff(f["N"]["T"], xi), 0)
chk("gluon T_B - T_N [C2 S2]", d["T"], (245 - 167 * xi) / sp.Integer(432))
chk("gluon N_fin [C2 S2]", d["N"], (17 + 5 * xi) / sp.Integer(48))
chk("BMHV gluon T pole [C2 S2] (2312.11291: 2(2+xi)/9)", sp.expand(f["B"]["T"]).coeff(ep, -1), 2 * (2 + xi) / sp.Integer(9))
TCA = (747 + 337 * xi - 30 * xi**2) / sp.Integer(864); NCA = -(73 + 67 * xi) / sp.Integer(1080)   # refL2b-confirmed
for lab, zG_CA, zG_C2 in (("longitudinal ('L' in tex)", TCA, d["T"]), ("KS (Gbar box Gbar)", TCA + NCA, d["T"] + d["N"])):
    zg_CA = sp.expand(zgG - zG_CA / 2); zg_C2 = sp.expand(-zG_C2 / 2)
    s = "%s: z_G = %s | %s ; z_c(CA) = %s ; z_g = %s | %s ; d_xi z_g = %s C_AS2 + %s C2S2" % (
        lab, sp.factor(zG_CA), sp.factor(zG_C2), sp.factor(sp.expand(zG_CA + 2 * D_cc)), sp.factor(zg_CA), sp.factor(zg_C2),
        sp.diff(zg_CA, xi), sp.diff(zg_C2, xi))
    print(s); out.write(s + "\n")
# L's actual 2-loop gauge counterterm (2610.38618): transverse piece relative to the longitudinal choice, xi = 1
TctL_CA, TctL_C2 = R(-271, 1152), R(5, 36)
s = "L's actual choice at xi=1: z_G = %s C_AS2, %s C2S2 ; z_g = %s C_AS2, %s C2S2" % (
    TCA.subs(xi, 1) + TctL_CA, d["T"].subs(xi, 1) + TctL_C2, zgG.subs(xi, 1) - (TCA.subs(xi, 1) + TctL_CA) / 2,
    -(d["T"].subs(xi, 1) + TctL_C2) / 2)
print(s); out.write(s + "\n")
