"""Track K, script 2: quark bilinears at one loop, RI'-MOM kinematics (zero momentum transfer, off-shell
4-dimensional p, p^2 = mu^2), general covariant gauge, exact in d.
Integrals and matrix algebra: the Track D engine calc/trackD/bmhv.py + d1_currents.amplitude (explicit
4+n dimensional matrices; audited and reproduced by the Track D referee).  Independent of kengine.py, whose
closed form Phi (k4_literature.py) predicts every HV-NDR difference found here.

RI' conditions:  Z_q from the p-slash part of the inverse propagator;  Z_Gamma Lambda_Gamma / Z_q = 1.
Vector Ward identity at q = 0:  Lambda_V^mu = d S^{-1}/dp_mu, so for mu perpendicular to p the bare
Lambda_V equals the bare Z_q factor.  Hence  C_Gamma = Z_Gamma^MSbar / Z_Gamma^RI' = [Lambda_Gamma / Lambda_V(perp)]
evaluated with MS-bar subtraction at mu^2 = p^2.
NDR values: gamma5 anticommutes, so Lambda[G g5] = Lambda[G] g5 exactly (no computation needed).
"""
import sys
sys.path.insert(0, '../trackD')
import sympy as sp
from bmhv import eps, expand_eps
from d1_currents import amplitude, with_gluon, xi

gE = sp.EulerGamma
def msbar(expr):
    """pole coefficient and MS-bar finite part of  (4 pi)^eps (p^2)^-eps int d^dk/pi^(d/2) ..."""
    s = sp.expand(expand_eps(expr, 1))
    pole = sp.simplify(s.coeff(eps, -1)); fin = sp.simplify(s.coeff(eps, 0) + gE * pole)
    assert gE not in fin.free_symbols, fin
    return sp.factor(pole), sp.expand(fin)

ops = {
 'S':        (lambda A: ['k', 'k'],                          lambda A: A.one),
 'P_HV':     (lambda A: ['k', A.g5, 'k'],                    lambda A: A.g5),
 'V_perp':   (lambda A: ['k', A.g[0], 'k'],                  lambda A: A.g[0]),
 'V_par':    (lambda A: ['k', A.g[3], 'k'],                  lambda A: A.g[3]),
 'A_perp':   (lambda A: ['k', A.g[0] @ A.g5, 'k'],           lambda A: A.g[0] @ A.g5),
 'A_par':    (lambda A: ['k', A.g[3] @ A.g5, 'k'],           lambda A: A.g[3] @ A.g5),
 'T_01':     (lambda A: ['k', A.g[0] @ A.g[1], 'k'],         lambda A: A.g[0] @ A.g[1]),
 'T_03':     (lambda A: ['k', A.g[0] @ A.g[3], 'k'],         lambda A: A.g[0] @ A.g[3]),
 'T5_01':    (lambda A: ['k', A.g[0] @ A.g[1] @ A.g5, 'k'],  lambda A: A.g[0] @ A.g[1] @ A.g5),
 'T5_03':    (lambda A: ['k', A.g[0] @ A.g[3] @ A.g5, 'k'],  lambda A: A.g[0] @ A.g[3] @ A.g5),
}
res = {}
for name, (inner, basis) in ops.items():
    res[name] = msbar(amplitude(lambda A: with_gluon(A, inner(A)), basis))
    print(f"   Lambda[{name:7s}] / (C_F a_s):  pole {str(res[name][0]):8s}  MS-bar finite {res[name][1]}")

print("\nHV - NDR (NDR: Lambda[G g5] = Lambda[G] g5), in units C_F a_s:")
dA = [sp.simplify(res['A_' + m][1] - res['V_' + m][1]) for m in ('perp', 'par')]
dP = sp.simplify(res['P_HV'][1] - res['S'][1])
dT = [sp.simplify(res['T5_' + m][1] - res['T_' + m][1]) for m in ('01', '03')]
print("   axial, mu perp / parallel to p :", dA, "  -> Z_5 = 1 - 4 C_F a_s   (Larin eq. (z5))")
print("   pseudoscalar                   :", dP, "      -> Z_5^p = 1 - 8 C_F a_s (Larin eq. (z5p))")
print("   tensor x gamma5, (01) / (03)   :", dT, "  -> no finite renormalization")
assert dA == [4, 4] and dP == 8 and dT == [0, 0]
for a, b in (('A_perp', 'V_perp'), ('P_HV', 'S'), ('T5_01', 'T_01')):
    assert sp.simplify(res[a][0] - res[b][0]) == 0
print("   [ok] gauge independent, same for both Lorentz structures; poles equal")

print("\nRI'-MOM -> MS-bar conversion factors  C_Gamma = 1 + c_Gamma C_F a_s  (a_s = alpha_s/4pi):")
V = res['V_perp'][1]
cS = sp.expand(res['S'][1] - V)
cT = sp.expand((res['T_01'][1] + res['T_03'][1]) / 2 - V)     # trace projection = average of the two structures
cA_hv = sp.expand((3 * res['A_perp'][1] + res['A_par'][1]) / 4 - (3 * res['V_perp'][1] + res['V_par'][1]) / 4)
cP_hv = sp.expand(res['P_HV'][1] - V)
print("   NDR:                c_V = c_A = 0 (Ward identities), c_S = c_P =", cS, ", c_T =", cT)
print("   HV, pure MS-bar:    c_A =", cA_hv, ", c_P =", cP_hv, "   (c_S, c_T as in NDR)")
print("   HV + Larin's finite renormalizations (Z_5 = 1-4C_F a_s, Z_5^p = 1-8C_F a_s):  c_A =", cA_hv - 4, ", c_P =", sp.expand(cP_hv - 8))
assert cA_hv - 4 == 0 and sp.expand(cP_hv - 8 - cS) == 0
print("   Landau gauge (xi=0): c_S = c_P =", cS.subs(xi, 0), " i.e. C_m = 1 -", cS.subs(xi, 0), "C_F a_s ;  c_T =", cT.subs(xi, 0))
print("   [the Landau-gauge values C_m = 1 - 4 C_F a_s and C_T = 1 agree with the RI'-MOM constants as remembered;")
print("    they are NOT in papers/ and are not claimed as sourced]")
