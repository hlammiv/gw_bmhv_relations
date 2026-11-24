"""Referee, parts A/B: four-quark operators (psibar1 G_A psi2)(psibar3 G_B psi4), four distinct flavours,
one loop, zero external momenta, Feynman gauge.  Own engine (rk_alg.py: explicit matrices + traces).

Diagram classes (derived by the referee from the momentum routing; s = sign of the product of propagators):
  a   gamma^al gamma^rho G_A gamma_rho gamma_al (x) G_B   (and the same on line B)        s = +
  b   gamma^al gamma^rho G_A (x) gamma_al gamma_rho G_B                                   s = -
  b'  G_A gamma^rho gamma^al (x) G_B gamma_rho gamma_al                                   s = -
  c1  gamma^al gamma^rho G_A (x) G_B gamma_rho gamma_al                                   s = +
  c2  G_A gamma^rho gamma^al (x) gamma_al gamma_rho G_B                                   s = +
each times  a_s * colour * (1/4) (1/eps + scheme-independent constant).
Colour:  O  (singlet currents):  a -> C_F O ;            b, b', c -> (Ot - O/N)/2
         Ot (colour crossed)  :  a, b, b' -> (O - Ot/N)/2 ; c -> C_F Ot
Finite scheme part of a structure (c0 + c1 eps) x tree:  colour * s * c1 / 4.
"""
import itertools, re, sys
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from rk_alg import Alg, rat, interp, nS

eps, N, tau = sp.symbols('epsilon N tau')
CF = (N**2 - 1) / (2 * N)
dd = 4 + nS
def e1(expr):   # (eps^0, eps^1) coefficients of a polynomial in n = -2 eps
    p = sp.expand(sp.sympify(expr).subs(nS, -2 * eps))
    return p.coeff(eps, 0), p.coeff(eps, 1)

# =====================================================================================================
# 1. NDR: linear maps of the five classes on B_j = sum_{|I|=j} G_I (x) G_I
# =====================================================================================================
TYPES = ('a', 'b', "b'", 'c1', 'c2')
def ndr_maps(D0, jmax=3, kmax=5):
    A = Alg(D0); g = A.g
    PP = np.array([g[a] @ g[r] for a in range(D0) for r in range(D0)])       # gamma^al gamma^rho
    PR = np.array([g[r] @ g[a] for a in range(D0) for r in range(D0)])       # gamma^rho gamma^al
    Kinv = {k: np.linalg.inv(A.prod(range(k))) for k in range(0, min(kmax, D0) + 1)}
    out = {}
    for j in range(0, jmax + 1):
        acc = {(t, k): 0 for t in TYPES for k in Kinv}
        for I in itertools.combinations(range(D0), j):
            G = A.prod(I)
            for k, Ki in Kinv.items():
                tG = A.tr(Ki @ G)
                left = np.einsum('aij,ji->a', PP, G @ Ki) / A.dim           # tr(Ki gam gam G)
                right = np.einsum('aij,ji->a', PR, Ki @ G) / A.dim          # tr(Ki G gam gam)
                sand = sum(A.tr(Ki @ g[a] @ g[r] @ G @ g[r] @ g[a]) for a in range(D0) for r in range(D0)) if tG != 0 else 0
                acc[('a', k)] += sand * tG
                acc[('b', k)] += np.sum(left * left)
                acc[("b'", k)] += np.sum(right * right)
                acc[('c1', k)] += np.sum(left * right)
                acc[('c2', k)] += np.sum(right * left)
        for (t, k), v in acc.items(): out[(t, j, k)] = rat(v)
    return out

print("1. NDR maps  class[B_j] = sum_k m_kj(n) B_k   (n = d - 4)")
raw = {}
DIMS = (6, 8, 10, 12)
for D0 in DIMS:
    for key, v in ndr_maps(D0).items(): raw.setdefault(key, {})[D0 - 4] = v
m = {key: interp(pts) for key, pts in raw.items()}
for t in TYPES:
    print(f"   {t:3s}[B_1] =", {k: sp.factor(m[(t, 1, k)]) for k in range(6) if m[(t, 1, k)] != 0})
# Lemma L B_k = (k+1) B_{k+1} + (d-k+1) B_{k-1}, checked against the engine for b[B_0] = L^2 B_0 and gamma^3 (x) gamma^3 = L^3 B_0
def Lpow(p):
    v = {0: sp.Integer(1)}
    for _ in range(p):
        w = {}
        for k, c in v.items():
            w[k + 1] = w.get(k + 1, 0) + (k + 1) * c
            if k >= 1: w[k - 1] = w.get(k - 1, 0) + (dd - k + 1) * c
        v = {k: sp.expand(c) for k, c in w.items() if sp.expand(c) != 0}
    return v
assert all(sp.expand(m[('b', 0, k)] - Lpow(2).get(k, 0)) == 0 for k in range(6))
L3 = Lpow(3); assert sp.expand(sum(m[('b', 1, k)] * 0 for k in range(6))) == 0
assert all(sp.expand(m[('b', 1, k)] - L3.get(k, 0)) == 0 for k in range(6)), "b[B_1] must equal L^3 B_0"
print("   gamma^3 (x) gamma^3 = L^3 B_0 =", L3, "  (= 6 B_3 + (3d-2) B_1)")
Xb = {k: m[('b', 1, k)] for k in (1, 3)}; Xc = {k: m[('c1', 1, k)] for k in (1, 3)}
assert sp.expand(Xb[1] + Xc[1] - (6 * dd - 4)) == 0 and sp.expand(Xb[3] + Xc[3]) == 0
print("   sum rule X_b + X_c = (6d - 4) V  [ok];  b' = b and c2 = c1 on B_1:", all(m[("b'", 1, k)] == m[('b', 1, k)] and m[('c2', 1, k)] == m[('c1', 1, k)] for k in (1, 3)))

# BMU (Aebischer-Pesut App. 'Generalised Greek Identities', a_i = 1):  b-type = 4(4 - eps) V,  c-type = 4(1 - 2 eps) V,  a = 4(1 - 2 eps) V
u = sp.Symbol('u')
b_red = sp.expand((Xb[1] + Xb[3] * (1 + u * eps)).subs(nS, -2 * eps))
usol = sp.solve(sp.Eq(b_red.coeff(eps, 1), -4), u)[0]
c_red = sp.expand((Xc[1] + Xc[3] * (1 + usol * eps)).subs(nS, -2 * eps))
print(f"   BMU: 16 - 4 eps for the b structure  <=>  B_3 -> (1 + {usol} eps) V (LL);  then c structure = {c_red.coeff(eps,0)} + ({c_red.coeff(eps,1)}) eps   [Greek: 4 - 8 eps]")
assert usol == sp.Rational(1, 3) and c_red.coeff(eps, 1) == -8 and c_red.coeff(eps, 0) == 4
a_red = e1(m[('a', 1, 1)]); print("   a structure on V:", sp.factor(m[('a', 1, 1)]), "->", a_red, " [Greek: 4 - 8 eps]")
assert a_red == (4, -8)

def rmat(coef):
    """coef: {'a': c1 (per line), 'b':, "b'":, 'c1':, 'c2':} eps-coefficients on the diagonal structure.
    returns {row: {col: coefficient}} rows/cols 'O','Ot' (finite scheme parts, units a_s)."""
    coef = {k: sp.sympify(v) for k, v in coef.items()}
    xs = (-(coef['b'] + coef["b'"]) + (coef['c1'] + coef['c2'])) / 4       # b, b', c1, c2 for O
    r = {}
    r['O'] = {'O': sp.simplify(CF * 2 * coef['a'] / 4 - xs / (2 * N)), 'Ot': sp.simplify(xs / 2)}
    xa = (2 * coef['a'] - (coef['b'] + coef["b'"])) / 4                     # a (both lines), b, b' for Ot
    r['Ot'] = {'O': sp.simplify(xa / 2), 'Ot': sp.simplify(-xa / (2 * N) + CF * (coef['c1'] + coef['c2']) / 4)}
    return r
ndr = rmat({'a': -8, 'b': -4, "b'": -4, 'c1': -8, 'c2': -8})
pole = rmat({'a': 4, 'b': 16, "b'": 16, 'c1': 4, 'c2': 4})
print("   poles (xi = 1, vertex diagrams): <O> =", pole['O'], "  [2411.19861 app:olc: (2C_F + 3/N) O - 3 Ot = (2C_F - 3(1-1/N)) Q - 3 E_F]")
assert sp.simplify(pole['O']['O'] - (2 * CF + 3 / N)) == 0 and pole['O']['Ot'] == -3
print("   r^NDR(BMU), VLL:", ndr)

# =====================================================================================================
# 2. HV: four-dimensional operators, d-dimensional gluon vertex and loop momentum
# =====================================================================================================
def ops4(A):
    g, PL, PR = A.g, A.PL, A.PR
    V = lambda P1, P2: [(g[mu] @ P1, g[mu] @ P2, 1) for mu in range(4)]
    S = lambda P1, P2: [(P1, P2, 1)]
    T = lambda P1, P2: [(g[mu] @ g[nu] @ P1, g[mu] @ g[nu] @ P2, -1) for mu in range(4) for nu in range(4) if mu != nu]
    d = {}
    for a, Pa in (('L', PL), ('R', PR)):
        for b, Pb in (('L', PL), ('R', PR)):
            d['V' + a + b] = V(Pa, Pb); d['S' + a + b] = S(Pa, Pb)
        d['T' + a + a] = T(Pa, Pa)
    return d
A4 = Alg(4); OPS4 = ops4(A4); NAMES = list(OPS4)
kron4 = {k: sum(c * np.kron(a, b) for a, b, c in v) for k, v in OPS4.items()}
BASIS4 = np.array([kron4[k].reshape(-1) for k in NAMES]).T
SUB4 = [I for r in range(5) for I in itertools.combinations(range(4), r)]

def hv_struct(D0, opname, typ, gluon_dim=None):
    """decompose the class-`typ` structure of the 4D operator on (4D operator basis) x (hat rank k = 0, 1, 2)."""
    A = Alg(D0); g = A.g; n0 = D0 - 4
    terms = ops4(A)[opname]
    ar = range(D0) if gluon_dim is None else range(gluon_dim)      # index of the gluon vertices
    As, Bs = [], []
    for GA, GB, c in terms:
        for al in ar:
            for rho in range(D0):
                pre, post = g[al] @ g[rho], g[rho] @ g[al]
                if typ == 'a':  As.append(c * pre @ GA @ post); Bs.append(GB)
                if typ == 'a2': As.append(c * GA); Bs.append(pre @ GB @ post)
                if typ == 'b':  As.append(c * pre @ GA); Bs.append(pre @ GB)
                if typ == "b'": As.append(c * GA @ post); Bs.append(GB @ post)
                if typ == 'c1': As.append(c * pre @ GA); Bs.append(GB @ post)
                if typ == 'c2': As.append(c * GA @ post); Bs.append(pre @ GB)
    As, Bs = np.array(As), np.array(Bs)
    res = {}
    hats = [(), (4,), (4, 5)][: 1 + min(2, n0)]
    for k, h in enumerate(hats):
        H = A.prod(h)
        inv = [np.linalg.inv(A.prod(I) @ H) for I in SUB4]
        tA = np.array([np.einsum('tij,ji->t', As, M) for M in inv]) / A.dim     # (16, T)
        tB = np.array([np.einsum('tij,ji->t', Bs, M) for M in inv]) / A.dim
        C = tA @ tB.T                                                           # C[I, J]
        W = sum(C[i, j] * np.kron(A4.prod(SUB4[i]), A4.prod(SUB4[j])) for i in range(16) for j in range(16) if abs(C[i, j]) > 1e-12)
        if isinstance(W, int): res[k] = {}; continue
        sol = np.linalg.lstsq(BASIS4, W.reshape(-1), rcond=None)[0]
        resid = np.abs(BASIS4 @ sol - W.reshape(-1)).max()
        res[k] = {nm: rat(x) for nm, x in zip(NAMES, sol) if abs(x) > 1e-9}
        res[k]['_resid'] = resid          # nonzero residual = 4D structure outside the S,V,T operator basis
    return res

def hv_poly(opname, typ, gluon_dim=None):
    raw = {}
    for D0 in (4, 6, 8, 10, 12):
        for k, dct in hv_struct(D0, opname, typ, gluon_dim).items():
            for nm, v in dct.items():
                raw.setdefault((k, nm), {})[D0 - 4] = v
    out = {}
    for (k, nm), pts in raw.items():
        if nm == '_resid':
            out[(k, nm)] = max(pts.values()); continue
        ns = [n0 for n0 in (0, 2, 4, 6, 8) if n0 >= k and (k == 0 or n0 >= 2)]
        ns = [n0 for n0 in ns if (k < 2 or n0 >= 2)]
        out[(k, nm)] = interp({n0: pts.get(n0, Fr(0)) for n0 in ns})
    return out

print("\n2. HV structures of V_LL = gbar^mu P_L (x) gbar_mu P_L   [hat rank 0 | 1 | 2 ; polynomials in n]")
HV = {}
for typ in ('a', 'b', "b'", 'c1', 'c2'):
    HV[typ] = hv_poly('VLL', typ)
    show = {k: {nm: sp.factor(v) for (kk, nm), v in HV[typ].items() if kk == k and nm != '_resid' and v != 0} for k in (0, 1, 2)}
    res = {k: HV[typ].get((k, '_resid'), 0) for k in (0, 1, 2)}
    print(f"   {typ:3s}: rank0 {show[0]} | rank1 {show[1]} (residual outside S,V,T basis {res[1]:.1f}) | rank2 {show[2]}")
print("   reading: rank 2 multiplies Bhat_2 = sum_{a<b} ghat^a ghat^b (x) ghat_a ghat_b;  sum_{ab} ghat^a ghat^b (x) ghat_a ghat_b = n + 2 Bhat_2,")
print("            so 'sum_ab = tau n + E_tau'  <=>  Bhat_2 -> (tau - 1) n / 2.   Naterop-Stoffer eq. (EvanescentFourFermionStructures): tau = 0.")
def hv_eps(typ, name='VLL'):
    c = HV[typ].get((0, name), 0) + HV[typ].get((2, name), 0) * (tau - 1) * nS / 2
    return sp.expand(e1(c)[1])
hvc = {t: hv_eps(t) for t in ('a', 'b', "b'", 'c1', 'c2')}
print("   eps-coefficients on V_LL (tau general):", hvc, "   [author: a 0, b -2 tau, c -2(2 - tau)]")
assert hvc['a'] == 0 and sp.expand(hvc['b'] + 2 * tau) == 0 and sp.expand(hvc['c1'] + 2 * (2 - tau)) == 0
flip = e1(HV['a'].get((0, 'VRL'), 0))
print("   same-line flip: V_LL -> V_RL with structure", sp.factor(HV['a'].get((0, 'VRL'), 0)), "-> finite", flip[1] / 4, "C_F per current  [author -2 C_F]")
assert flip == (0, -8)
hv = rmat(hvc)
print("   r^HV(tau), VLL chirality-conserving:", hv)
D = {r: {c: sp.factor(sp.simplify(hv[r][c] - ndr[r][c])) for c in ('O', 'Ot')} for r in ('O', 'Ot')}
print("\n3. Delta r = r^HV(tau) - r^NDR(BMU), VLL:", D)
for t0, tgt in ((0, [[4 * CF, 0], [1, (N**2 - 2) / N]]), (1, [[(2 * N**2 - 3) / N, 1], [sp.Rational(3, 2), 3 * (N**2 - 2) / (2 * N)]])):
    ok = all(sp.simplify(D[r][c].subs(tau, t0) - tgt[i][j]) == 0 for i, r in enumerate(('O', 'Ot')) for j, c in enumerate(('O', 'Ot')))
    print(f"   tau = {t0}: author's matrix reproduced: {ok}"); assert ok
# Track D's two numbers: same-line (class a) part only
sl_ndr = rmat({'a': -8, 'b': 0, "b'": 0, 'c1': 0, 'c2': 0}); sl_hv = rmat({'a': 0, 'b': 0, "b'": 0, 'c1': 0, 'c2': 0})
print("   SAME-LINE part only, NDR - HV:  <Q2=O>:", {c: sp.factor(sl_ndr['O'][c] - sl_hv['O'][c]) for c in ('O', 'Ot')}, " <Q1=Ot>:", {c: sp.factor(sl_ndr['Ot'][c] - sl_hv['Ot'][c]) for c in ('O', 'Ot')})
print("      = -4 C_F Q2  and  -2 (Q2 - Q1/N): Track D's numbers, as SAME-LINE parts.")
assert sp.simplify(sl_ndr['O']['O'] + 4 * CF) == 0 and sl_ndr['Ot']['O'] == -2 and sp.simplify(sl_ndr['Ot']['Ot'] - 2 / N) == 0
print("   FULL NDR(BMU) - HV(tau):  <Q2>:", {c: sp.factor(-D['O'][c]) for c in ('O', 'Ot')}, "  <Q1>:", {c: sp.factor(-D['Ot'][c]) for c in ('O', 'Ot')})
bk = sp.factor(D['O']['O'] + D['O']['Ot'])
print("   B_K (Delta F = 2, Ot = O by Fierz, E_F renormalised to zero): Delta r =", bk, " ; author (N-1)(2N+2+tau)/N :", sp.simplify(bk - (N - 1) * (2 * N + 2 + tau) / N) == 0)
print("      N = 3: tau = 0, 1, 2 ->", [bk.subs({N: 3, tau: t}) for t in (0, 1, 2)])
print("      decomposition at general tau:  same-line 4 C_F  +  cross-line", sp.factor(bk - 4 * CF), " = tau (N-1)/N")
xl = {t: sp.factor(-s * (hvc[t] - {'b': -4, "b'": -4, 'c1': -8, 'c2': -8}[t]) / 4) for t, s in (('b', 1), ("b'", 1), ('c1', -1), ('c2', -1))}
print("      individual cross-line diagrams (coefficient of (Ot - O/N)/2, HV - BMU):", xl, " -> they cancel at tau = 0 only in the sum")
# Q+- mixing
def pm(r):
    cO = (r['O']['O'] + r['Ot']['O']) / 2; cOt = (r['O']['Ot'] + r['Ot']['Ot']) / 2     # <Q+> = cO O + cOt Ot
    dO = (r['O']['O'] - r['Ot']['O']) / 2; dOt = (r['O']['Ot'] - r['Ot']['Ot']) / 2     # <Q->
    return sp.factor(cO - cOt), sp.factor(dO + dOt)                                     # r_{+-}, r_{-+}
print("\n4. Fierz breaking:  (r_+-, r_-+):  HV(tau)", pm(hv), " ; NDR(BMU)", pm(ndr))
print("      HV tau=0:", [x.subs(tau, 0) for x in pm(hv)], " tau=1:", [sp.factor(x.subs(tau, 1)) for x in pm(hv)], " tau=2:", [x.subs(tau, 2) for x in pm(hv)])
print("   Flavour test, Delta S = 1 current-current sector.  A = (sbar u)(ubar d), B = (sbar d)(ubar u), singlet currents;")
print("   At, Bt colour crossed.  4D: At = B, Bt = A.  u <-> d exchange of the quark fields maps A <-> B exactly in any flavour-blind scheme.")
rOO, rOt, rtO, rtt = hv['O']['O'], hv['O']['Ot'], hv['Ot']['O'], hv['Ot']['Ot']
print("     flavour-projected '27-like' A + B:  <A+B> = (r_OO + r_OOt)(A+B)                    antisymmetric admixture: 0 (every tau)")
adm = sp.factor(((rOO + rtO) - (rOt + rtt)) / 2)
print("     colour-mixed form  A + At (= A + B in 4D, the form used when Fierz identities reduce the basis):")
print("        <A + At> has an (A - B) [pure (8,1)] component with finite coefficient", adm, "a_s ;  tau=0:", sp.factor(adm.subs(tau, 0)), ", N=3:", adm.subs({tau: 0, N: 3}))
adm8 = sp.factor(((rOO - rtO) + (rOt - rtt)) / 2)
print("        <A - At> (= A - B in 4D, 'pure (8,1)') has an (A + B) [contains (27,1)] component", adm8, "a_s ; tau=0:", sp.factor(adm8.subs(tau, 0)), ", N=3:", adm8.subs({tau: 0, N: 3}))
print("     NDR(BMU): both vanish:", pm(ndr))

# Di Noi variant: four-dimensional gluon vertex
dn = hv_poly('VLL', 'a', gluon_dim=4)
print("\n5. BMHV with 4D gluon vertex (Di Noi et al): same-line structure", {nm: sp.factor(v) for (k, nm), v in dn.items() if nm != '_resid' and v != 0},
      "-> diagonal eps-coeff", e1(dn.get((0, 'VLL'), 0))[1], ", flip", e1(dn.get((0, 'VRL'), 0))[1] / 4, "C_F per current (half of HV)")
dnb = hv_poly('VLL', 'b', gluon_dim=4); dnc = hv_poly('VLL', 'c1', gluon_dim=4)
print("   cross-line, 4D vertex: b", {(k, nm): sp.factor(v) for (k, nm), v in dnb.items() if nm != '_resid' and v != 0}, " c", {(k, nm): sp.factor(v) for (k, nm), v in dnc.items() if nm != '_resid' and v != 0})

# =====================================================================================================
# 6. Gorbahn-Jaeger-Kvedaraite: E_1 definition, finite constants Z_{E1 Q}, Z_{E2 Q}
# =====================================================================================================
print("\n6. 2411.19861")
Dm = dd
kap1 = (Dm - 10) * Dm + 8
beta3 = sp.factor(-(kap1 + L3[1]) / L3[3])           # gamma^3(x)gamma^3 + kap1 V = evanescent  =>  B_3 -> beta3 V
print("   Pi_mu-evanescence of g^3(x)g^3 + c Q requires c = +((D-10)D+8): then B_3 ->", beta3, " = ", sp.series(beta3.subs(nS, -2 * eps), eps, 0, 3))
print("   with the printed sign, E_1 = g^3(x)g^3 - ((D-10)D+8) Q -> (16 + 16) Q = 32 Q at D = 4.  4D value of g^3(x)g^3 on LL:", (L3[1] + L3[3]).subs(nS, 0))
# check Pi_mu directly: Pi_mu(G1 (x) G2) = tr gamma^mu G1 gamma_mu G2 ; on B_k: sum_I tr(g G_I g G_I)
for D0 in (4, 6, 8):
    A = Alg(D0)
    def Pi(k): return sum(A.tr(A.g[mu] @ A.prod(I) @ A.g[mu] @ A.prod(I)) for mu in range(D0) for I in itertools.combinations(range(D0), k)).real
    val = (L3[1].subs(nS, D0 - 4) * Pi(1) + L3[3].subs(nS, D0 - 4) * Pi(3)) / Pi(1)
    assert abs(val + kap1.subs(nS, D0 - 4)) < 1e-9, (D0, val)
print("   [ok] Pi_mu[g^3(x)g^3]/Pi_mu[Q] = -((D-10)D+8) at D = 4, 6, 8 (explicit traces): sign misprint in eq. (eq:E1) confirmed;")
print("        the paper's own G_3^s (same gamma^3 structure, '+ (D(D-10)+8) p1.p2 Q^s') has the consistent sign.")
L5 = Lpow(5)
k3 = (Dm - 2) * (Dm * ((Dm - 26) * Dm + 152) - 128)
beta5 = sp.factor((k3 - L5[1] - L5[3] * beta3) / L5[5])
print("   eq. (eq:E3): g^5(x)g^5 -> (D-2)(D((D-26)D+152)-128) Q =", sp.series(k3.subs(nS, -2 * eps), eps, 0, 2), " => B_5 ->", sp.series(beta5.subs(nS, -2 * eps), eps, 0, 3))
for D0 in (6, 8):
    A = Alg(D0)
    def Pi(k): return sum(A.tr(A.g[mu] @ A.prod(I) @ A.g[mu] @ A.prod(I)) for mu in range(D0) for I in itertools.combinations(range(D0), k)).real
    val = sum(L5[k].subs(nS, D0 - 4) * Pi(k) for k in (1, 3, 5)) / Pi(1)
    assert abs(val - k3.subs(nS, D0 - 4)) < 1e-6, (D0, val, k3.subs(nS, D0 - 4))
print("   [ok] Pi_mu[g^5(x)g^5]/Pi_mu[Q] = (D-2)(D((D-26)D+152)-128) at D = 6, 8: eq. (eq:E3) as printed is right")
beta = {1: 1, 3: beta3, 5: beta5}
c1E = {}
for t in TYPES:
    red = sum((L3[3] * m[(t, 3, k)] + (L3[1] + kap1) * m[(t, 1, k)]) * beta[k] for k in (1, 3, 5))
    c0, c1 = e1(sp.cancel(sp.series(sp.cancel(red).subs(nS, -2 * eps), eps, 0, 2).removeO()).subs(eps, -nS / 2))
    assert c0 == 0, (t, c0)
    c1E[t] = c1
print("   E_1^s inserted in the five classes: O(eps^0) vanishes in each; eps-coefficients", c1E)
rE = rmat({'a': c1E['a'], 'b': c1E['b'], "b'": c1E["b'"], 'c1': c1E['c1'], 'c2': c1E['c2']})
z1 = sp.factor(rE['O']['O'] + rE['O']['Ot']); z2 = sp.factor(rE['Ot']['O'] + rE['Ot']['Ot'])
print("   finite <E_1> on Q (O + Ot -> Q):", z1, "  target 24(2C_F + 1 - 1/N) =", sp.factor(24 * (2 * CF + 1 - 1 / N)))
print("   finite <E_2> on Q             :", z2, "  target 48(1 - 1/N)        =", sp.factor(48 * (1 - 1 / N)))
assert sp.simplify(z1 - 24 * (2 * CF + 1 - 1 / N)) == 0 and sp.simplify(z2 - 48 * (1 - 1 / N)) == 0
print("   [ok] both finite constants of app:olc reproduced (sign as in the printed matrix elements)")
import pickle
pickle.dump({'hv': hv, 'ndr': ndr}, open('rk2_results.pkl', 'wb'))
