"""Referee, part B(i): quark bilinears at one loop, zero momentum transfer, off-shell p (4-dimensional,
p^2 = mu^2), general covariant gauge, massless, Euclidean.  Own integrals (Feynman parameters, exact in d)
and own explicit matrices.

  Lambda_Gamma = g^2 C_F int d^dk/(2pi)^d  [ g_a kslash Gamma kslash g_a / (k^4 q^2)
                                           - (1-xi) qslash kslash Gamma kslash qslash / (k^4 q^4) ],  q = p - k.
k = l + x p.  Tensor integrals: l^m l^n -> delta l^2/d, l^4 -> (3 pairings) l^4/(d(d+2)).
MS-bar at mu^2 = p^2: multiply by exp(eps gamma_E), drop (4 pi)^eps; units C_F a_s, a_s = g^2/16 pi^2.

Stated RI' condition:  Z_q from the pslash part of S^-1;  Z_Gamma tr[Lambda_Gamma P_Gamma]/Z_q = 1 with
P_Gamma the tree structure (trace projector, summed over Lorentz components).  Vector Ward identity at
q = 0, Lambda_V^mu = dS^-1/dp_mu, gives the MS-bar pslash coefficient of S^-1 as Lambda_V(mu perp p).
Hence  C_Gamma = O^MSbar/O^RI' = 1 + C_F a_s (f_Gamma - f_Vperp), f = MS-bar finite part.
"""
import itertools
from fractions import Fraction as Fr
import sympy as sp
import numpy as np
from rk_alg import Alg, rat, interp, nS

eps, xi = sp.symbols('epsilon xi')
d = 4 - 2 * eps

def contributions(A, Gam):
    """returns {(part, i, j, jl): number}  with x^i y^j (y = 1-x) from the p-coefficients and jl = number of l pairs;
    number = normalised trace projection on Gam at this D0 (tensor-integral pairings summed, WITHOUT 1/d factors)."""
    D0 = A.D0; p = A.g[3]; Ginv = np.linalg.inv(Gam)
    out = {}
    def add(part, slots, coef):
        mom = [k for k, s in enumerate(slots) if isinstance(s, str)]
        for r in (0, 2, 4):
            for S in itertools.combinations(mom, r):
                i = sum(1 for k in mom if k not in S and slots[k] == 'K')
                j = sum(1 for k in mom if k not in S and slots[k] == 'Q')
                sign = (-1) ** sum(1 for k in S if slots[k] == 'Q')
                if r == 0: pairings = [()]
                elif r == 2: pairings = [((S[0], S[1]),)]
                else: pairings = [((S[0], S[1]), (S[2], S[3])), ((S[0], S[2]), (S[1], S[3])), ((S[0], S[3]), (S[1], S[2]))]
                tot = 0
                for pr in pairings:
                    for idx in itertools.product(range(D0), repeat=len(pr)):
                        asg = {}
                        for (a, b), m in zip(pr, idx): asg[a] = m; asg[b] = m
                        M = A.one
                        for k, s in enumerate(slots):
                            M = M @ (A.g[asg[k]] if k in asg else (p if isinstance(s, str) else s))
                        tot += A.tr(M @ Ginv)
                key = (part, i, j, r // 2)
                out[key] = out.get(key, 0) + coef * sign * tot
    for a in range(D0):
        add('F', [A.g[a], 'K', Gam, 'K', A.g[a]], 1)
    add('G', ['Q', 'K', Gam, 'K', 'Q'], 1)
    return out

def J(part, i, j, jl):
    a, b = (2, 1) if part == 'F' else (2, 2)
    s = a + b
    e = d / 2 + jl - s
    lint = {0: 1, 1: sp.Rational(1, 2), 2: sp.Rational(1, 4)}[jl] * sp.gamma(s - jl - d / 2) / sp.gamma(s)
    pref = sp.gamma(s) / (sp.gamma(a) * sp.gamma(b))
    xi_, yj = i + (b - 1), j + (a - 1)
    beta = sp.gamma(xi_ + e + 1) * sp.gamma(yj + e + 1) / sp.gamma(xi_ + yj + 2 * e + 2)
    return pref * lint * beta

def vertex(name, build):
    data = {}
    for D0 in (4, 6, 8, 10):
        A = Alg(D0)
        for k, v in contributions(A, build(A)).items():
            data.setdefault(k, {})[D0 - 4] = rat(v)
    tot = 0
    for (part, i, j, jl), pts in data.items():
        pts = {n0: pts.get(n0, Fr(0)) for n0 in (0, 2, 4, 6)}
        poly = interp(pts).subs(nS, -2 * eps)
        if poly == 0: continue
        tot += (1 if part == 'F' else -(1 - xi)) * poly * J(part, i, j, jl)
    ser = sp.series(sp.expand_func(tot) * sp.exp(eps * sp.EulerGamma), eps, 0, 1).removeO()
    ser = sp.expand(sp.simplify(ser))
    pole = sp.simplify(ser.coeff(eps, -1)); fin = sp.simplify(ser.coeff(eps, 0))
    assert sp.simplify(ser.coeff(eps, -2)) == 0
    return sp.expand(pole), sp.expand(fin)

ops = {
 'S': lambda A: A.one, 'P_HV': lambda A: A.g5,
 'V_perp': lambda A: A.g[0], 'V_par': lambda A: A.g[3],
 'A_perp': lambda A: A.g[0] @ A.g5, 'A_par': lambda A: A.g[3] @ A.g5,
 'T_01': lambda A: A.g[0] @ A.g[1], 'T_03': lambda A: A.g[0] @ A.g[3],
 'T5_01': lambda A: A.g[0] @ A.g[1] @ A.g5, 'T5_03': lambda A: A.g[0] @ A.g[3] @ A.g5,
}
res = {}
print("One-loop vertex, units C_F a_s, MS-bar at mu^2 = p^2 (referee engine):")
for name, b in ops.items():
    res[name] = vertex(name, b)
    print(f"   {name:7s}: pole {str(res[name][0]):8s} finite {res[name][1]}")
f = {k: v[1] for k, v in res.items()}
for a, b in (('A_perp', 'V_perp'), ('A_par', 'V_par'), ('P_HV', 'S'), ('T5_01', 'T_01'), ('T5_03', 'T_03')):
    assert sp.expand(res[a][0] - res[b][0]) == 0
print("\nHV - NDR  (NDR: gamma5 anticommutes out, Lambda[G g5] = Lambda[G] g5):")
print("   axial (perp, par):", sp.expand(f['A_perp'] - f['V_perp']), sp.expand(f['A_par'] - f['V_par']), "  [claim 4 C_F; Larin Z_5 = 1 - 4 C_F a]")
print("   pseudoscalar     :", sp.expand(f['P_HV'] - f['S']), "  [claim 8 C_F; Larin Z_5^p = 1 - 8 C_F a]")
print("   tensor x gamma5  :", sp.expand(f['T5_01'] - f['T_01']), sp.expand(f['T5_03'] - f['T_03']), "  [claim 0]")
assert sp.expand(f['A_perp'] - f['V_perp']) == 4 and sp.expand(f['A_par'] - f['V_par']) == 4
assert sp.expand(f['P_HV'] - f['S']) == 8 and sp.expand(f['T5_01'] - f['T_01']) == 0 and sp.expand(f['T5_03'] - f['T_03']) == 0
print("\nWard identity check: f_Vpar - f_Vperp =", sp.expand(f['V_par'] - f['V_perp']), " (= 2 p^2 dsigma/dp^2; sigma = 1 + C_F a_s xi (1 - ln p^2/mu^2) needs -2 xi)")
Vp = f['V_perp']
cS = sp.expand(f['S'] - Vp)
cT = sp.expand((f['T_01'] + f['T_03']) / 2 - Vp)          # trace projector over 6 components: 3 of type (0i perp), 3 containing p
cT_perp, cT_par = sp.expand(f['T_01'] - Vp), sp.expand(f['T_03'] - Vp)
cV_trace = sp.expand((3 * f['V_perp'] + f['V_par']) / 4 - Vp)
cA_hv_trace = sp.expand((3 * f['A_perp'] + f['A_par']) / 4 - Vp)
print("\nConversion constants c_Gamma (C = 1 + c C_F a_s):")
print("   c_S = c_P(NDR) =", cS, "   [claim 4 + xi]")
print("   c_T (trace projector) =", cT, "  ; single components: perp-perp", cT_perp, ", containing p", cT_par, "   [claim -xi]")
print("   c_V: transverse projector 0 by construction; gamma_mu-trace projector:", cV_trace, "  <-- NOT 0 for xi != 0")
print("   c_A (HV, poles only): transverse", sp.expand(f['A_perp'] - Vp), "; gamma_mu-trace", cA_hv_trace, " ; c_P (HV, poles only) =", sp.expand(f['P_HV'] - Vp))
assert cS == 4 + xi and cT == -xi
