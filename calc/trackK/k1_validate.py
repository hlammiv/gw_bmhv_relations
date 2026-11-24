"""Track K, script 1: validation of the engine against literature numbers that are in papers/.

 V1  Greek identities of the BMU scheme as listed in Aebischer-Pesut 2208.10513, App. 'Generalised
     Greek Identities' (a_i = ... = 1): four-dimensional parts recomputed; O(eps) parts checked for
     mutual consistency with exact d-dimensional algebra and converted to rules for B_k.
 V2  Gorbahn-Jaeger-Kvedaraite 2411.19861: evanescent structures E_1^s, E_3^s (trace projection),
     one-loop pole structure of <Q> (first equation of App. 'One-loop counterterms'),
     and the FINITE constants Z_{E_1 Q}^{(1,0)}, Z_{E_2 Q}^{(1,0)}.
 V3  Aebischer-Pesut one-loop QCD shifts of Fierz identities in the BMU scheme,
     Tabs. tab:scalar and tab:tensor (four-quark rows), and the vanishing shifts of tab:V4quark, tab:SLR.
"""
import sympy as sp
from kengine import *
import kengine

ok = lambda s: print("   [ok]", s)


def ck_of(fn, ns=(2, 4, 6, 8)):
    return interp_dicts({n: bk_coeffs(fn(4 + n), 4 + n) for n in ns})


def strings(D, left1, right1, left2, right2, kind):
    """sum over al,be of (L1 G R1) (x) (L2 G R2) with L/R built from the index pair (al,be)."""
    W = op_ndr(kind, D)
    t = {}
    for al in range(D):
        for be in range(D):
            def m(order):
                if order is None: return None, 1
                i, j = (al, be) if order == 'ab' else (be, al)
                if i == j: return 0, 1
                return (1 << i) | (1 << j), bsign(1 << i, 1 << j)
            (L1, s1), (R1, s2), (L2, s3), (R2, s4) = m(left1), m(right1), m(left2), m(right2)
            t = tadd(t, tact(W, L1=L1, R1=R1, L2=L2, R2=R2), s1 * s2 * s3 * s4)
    return t


print("V1. Greek identities (BMU), d-dimensional gamma5-free strings decomposed on B_k")
d = 4 + nsym
e1 = lambda p: sp.expand(sp.sympify(p).subs(nsym, -2 * eps))
# vector: G g_a g_b (x) G g^a g^b  and  G g_a g_b (x) g^b g^a G
Vsame = ck_of(lambda D: strings(D, None, 'ab', None, 'ab', 'V'))
Vrev = ck_of(lambda D: strings(D, None, 'ab', 'ba', None, 'V'))
print("   g_mu g_a g_b (x) g^mu g^a g^b       =", Vsame, " (B_1, B_3)")
print("   g_mu g_a g_b (x) g^b g^a g^mu       =", Vrev)
assert sp.expand(Vsame[1] + Vrev[1] - (6 * d - 4)) == 0 and Vsame[3] == 6 and Vrev[3] == -6
ok("sum rule X + X_rev = (6d-4) g(x)g, and X = 6 B_3 + (3d-2) B_1")
# 4D: B_3 -> +V (LL), -V (LR).  BMU: LL same 4(4 - eps), rev 4(1 - 2 eps); LR same 4(1 + eps), rev 16(1 - eps)
a3 = sp.symbols('a3')
solLL = sp.solve(sp.expand(e1(Vsame[1]) + 6 * (1 + a3 * eps) - (16 - 4 * eps)).coeff(eps, 1), a3)[0]
assert sp.expand(e1(Vrev[1]) - 6 * (1 + solLL * eps) - (4 - 8 * eps)) == 0
solLR = sp.solve(sp.expand(e1(Vsame[1]) + 6 * (-1 + a3 * eps) - (4 + 4 * eps)).coeff(eps, 1), a3)[0]
assert sp.expand(e1(Vrev[1]) - 6 * (-1 + solLR * eps) - (16 - 16 * eps)) == 0
print(f"   BMU rules: B_3 -> (1 + {solLL} eps) V  [LL];   B_3 -> (-1 + {solLR} eps) V  [LR]")
ok("VLL: 4(4-eps) and 4(1-2eps) are mutually consistent; VLR: 4(1+eps) and 16(1-eps) are mutually consistent")
# scalar
Ssame = ck_of(lambda D: strings(D, None, 'ab', None, 'ab', 'S'))
Srev = ck_of(lambda D: strings(D, None, 'ba', 'ab', None, 'S'))
print("   g_a g_b (x) g^a g^b =", Ssame, ";  g_b g_a (x) g^a g^b =", Srev)
assert Ssame == {0: nsym + 4, 2: 2} and Srev == {0: nsym + 4, 2: -2}
b2 = sp.symbols('b2')
solS = sp.solve(sp.expand(e1(Ssame[0]) + 2 * b2 * eps - (4 + 4 * eps)), b2)[0]
assert sp.expand(e1(Srev[0]) - 2 * solS * eps - (4 - 8 * eps)) == 0
print(f"   BMU rule: B_2 -> {solS} eps S  [LR]   (SLR: 4(1+eps), 4(1-2eps)); SLL: (4-2eps) -+ T exact, no rule needed")
ok("SLR identities mutually consistent; SLL identities are exact d-dimensional algebra (T = -2 B_2)")
# tensor
Tsame = ck_of(lambda D: strings(D, None, 'ab', None, 'ab', 'T'))
Trev = ck_of(lambda D: strings(D, None, 'ab', 'ba', None, 'T'))
Tsame_out = ck_of(lambda D: strings(D, 'ab', None, 'ab', None, 'T'))
print("   sig g_a g_b (x) sig g^a g^b =", Tsame)
print("   sig g_a g_b (x) g^b g^a sig =", Trev)
assert Tsame == Tsame_out
u, v = sp.symbols('u v')
def tl(ck):   # LL sector: c0 S + c2 (-T/2) + c4 ((1+u eps) S + v eps T)
    return (sp.expand(e1(ck[0]) + e1(ck[4]) * (1 + u * eps)), sp.expand(-e1(ck[2]) / 2 + e1(ck[4]) * v * eps))
s1, t1 = tl(Tsame); s2, t2 = tl(Trev)
assert s1.coeff(eps, 0) == -48 and t1.coeff(eps, 0) == 12 and s2.coeff(eps, 0) == 48 and t2.coeff(eps, 0) == 12
sol = sp.solve([s1.coeff(eps, 1) - 80, t1.coeff(eps, 1) + 6], [u, v], dict=True)[0]
print(f"   BMU rule from -(48-80eps) S + (12-6eps) T:  B_4 -> (1 + ({sol[u]}) eps) S + ({sol[v]}) eps T  [LL]")
chk = (s2.coeff(eps, 1).subs(sol), t2.coeff(eps, 1).subs(sol))
print(f"   second TLL identity then gives ({48} + ({chk[0]}) eps) S + (12 + ({chk[1]}) eps) T;  listed: (48 - 80 eps) S + (12 - 14 eps) T")
assert chk == (-80, -14)
assert (sol[u], sol[v]) == (kengine.BMU_U, kengine.BMU_V)
ok("the two TLL Greek identities are mutually consistent and fix (u, v)")

print("\nV2. Gorbahn-Jaeger-Kvedaraite 2411.19861")
# trace projection Pi_mu(G1 (x) G2) = tr g^mu G1 g_mu G2 on gamma5-free strings
def proj_mu(t, D):
    tot = 0
    for (S, T), val in t.items():
        for m in range(D):
            x = emul(emul(gam(m), {S: Fr(1)}), emul(gam(m), {T: Fr(1)}))
            tot += val * x.get(0, 0)
    return tot
def gstring(D, k):
    t = tprod(ONE, ONE)
    for _ in range(k):
        u = {}
        for m in range(D):
            u = tadd(u, tact(t, L1=1 << m, L2=1 << m))
        t = u
    return t
r3, r5 = {}, {}
for n in (0, 2, 4, 6):
    D = 4 + n
    q = proj_mu(op_ndr('V', D), D)
    r3[n] = {0: proj_mu(gstring(D, 3), D) / q}
    if n <= 4: r5[n] = {0: proj_mu(gstring(D, 5), D) / q}
p3 = interp_dicts(r3)[0]
dd = sp.symbols('D')
tgt3 = -((dd - 10) * dd + 8)
print("   Pi_mu[g^3 (x) g^3]/Pi_mu[Q] =", sp.factor(p3.subs(nsym, dd - 4)), "=", e1(p3), " (n=-2eps)")
assert sp.expand(p3.subs(nsym, dd - 4) - tgt3) == 0
print("   => E_1^s = g^3(x)g^3 + ((D-10)D+8) Q^s.  Eq. (eq:E1) of 2411.19861 prints  - ((D-10)D+8) Q^s :")
print("      as printed the 4D limit would be -16; apparent sign misprint in that equation (E_3 is consistent, next line).")
tgt5 = (dd - 2) * (dd * ((dd - 26) * dd + 152) - 128)
vals = {n: r5[n][0] for n in r5}
assert all(sp.Rational(vals[n]) == tgt5.subs(dd, 4 + n) for n in vals)
print("   Pi_mu[g^5 (x) g^5]/Pi_mu[Q] = (D-2)(D((D-26)D+152)-128) at D = 4, 6, 8 :", [str(vals[n]) for n in sorted(vals)],
      "; expansion", sp.series(tgt5.subs(dd, 4 - 2 * eps), eps, 0, 2).removeO())
ok("E_3^s of eq. (eq:E3) reproduced; first two terms 256 - 224 eps as in eq. (eq:evabasisBG)")

# one-loop <Q>, Q = VLL colour singlet, NDR.  Decompose every class on B_1, B_3 and express through
# Q and E_1 := 6 B_3 + (3d-2) B_1 - f(eps) B_1  with f = 16 - 4 eps - 4 eps^2  (trace projection)
f3 = e1(p3)
ndrV = ndr_one_loop('V')
def to_QE(ck):   # c1 B_1 + c3 B_3 = alpha Q + beta E_1
    c1_, c3_ = e1(ck.get(1, 0)), e1(ck.get(3, 0))
    beta = c3_ / 6
    alpha = sp.expand(c1_ - beta * (3 * (4 - 2 * eps) - 2) + beta * f3)
    return alpha, beta
QE = {c: to_QE(ndrV[c]) for c in CLASSES}
pole = assemble({c: {'Q': QE[c][0].subs(eps, 0), 'E1': QE[c][1].subs(eps, 0)} for c in CLASSES})
print("   <Q>^{1-loop} poles (Feynman gauge, vertex diagrams only):", pole['O'])
# expected: (2 C_F - 3(1 - 1/N)) Q - 3 E_F + (1/2N) E_1 - (1/2) E_2 with E_F = Qt - Q, i.e.
#   Q: 2CF + 3/N , Qt: -3 , E1 singlet: 1/(2N), E1 crossed (= E_2): -1/2
exp = {('Q', 'O'): 2 * CF + 3 / Nc, ('Q', 'Ot'): -3, ('E1', 'O'): 1 / (2 * Nc), ('E1', 'Ot'): -sp.Rational(1, 2)}
assert all(sp.simplify(pole['O'][k] - exp[k]) == 0 for k in exp) and len(pole['O']) == 4
ok("first equation of App. 'One-loop counterterms' at xi=1: (2C_F - 3(1-1/N))Q - 3 E_F + E_1/(2N) - E_2/2")
fin = assemble({c: {'Q': QE[c][0].coeff(eps, 1)} for c in CLASSES})
print("   finite scheme part of <Q>, <Qt> in this (Greek/GJK) scheme:", fin)
assert sp.simplify(fin['O'][('Q', 'O')] - fin['Ot'][('Q', 'Ot')]) == 0 and sp.simplify(fin['O'][('Q', 'Ot')] - fin['Ot'][('Q', 'O')]) == 0
ok("Fierz symmetric: <E_F> = <Qt> - <Q> has no finite projection on Q, Qt  [Z_{E_F Q}^{(1,0)} = 0]")

# insertion of E_1 (singlet colour) and E_2 (crossed colour): finite projection on Q
f5 = sp.series(tgt5.subs(dd, 4 - 2 * eps), eps, 0, 3).removeO()
ndrG3 = ndr_one_loop(None, pre=lambda D: gstring(D, 3), ns=(2, 4, 6, 8, 10))
def to_Q_only(ck):
    """c1 B_1 + c3 B_3 + c5 B_5 -> coefficient of Q after setting E_1 = E_3 = 0 (Greek projection).
       g^3(x)g^3 = 6 B_3 + (3d-2) B_1 = f3 Q + E_1;  g^5(x)g^5 = 120 B_5 + p B_3 + q B_1 = f5 Q + E_3."""
    return sum(e1(ck.get(k, 0)) * PHYS[k] for k in (1, 3, 5))
# physical values of B_1, B_3, B_5 in the Greek scheme: need g^5 (x) g^5 on B_k
g5ck = ck_of(lambda D: gstring(D, 5), ns=(2, 4, 6, 8, 10, 12))
PHYS = {1: sp.Integer(1)}
PHYS[3] = sp.expand((f3 - (3 * (4 - 2 * eps) - 2)) / 6)
PHYS[5] = sp.expand((f5 - e1(g5ck[3]) * PHYS[3] - e1(g5ck[1])) / e1(g5ck[5]))
print("   Greek-scheme values: B_3 ->", PHYS[3], ";  B_5 ->", sp.expand(PHYS[5]), " (to O(eps^2))")
ins = {c: sp.expand(to_Q_only(ndrG3[c]) - f3 * to_QE(ndrV[c])[0]) for c in CLASSES}   # <g^3 x g^3 - f3 Q>, Q part
assert all(sp.expand(ins[c]).coeff(eps, 0) == 0 for c in CLASSES)
ok("E_1 insertions have no pole proportional to Q (evanescence at O(eps^0))")
finE = assemble({c: {'Q': sp.expand(ins[c]).coeff(eps, 1)} for c in CLASSES})
ZE1 = sp.simplify(finE['O'][('Q', 'O')] + finE['O'].get(('Q', 'Ot'), 0))      # Qt = Q + E_F
ZE2 = sp.simplify(finE['Ot'][('Q', 'O')] + finE['Ot'].get(('Q', 'Ot'), 0))
print("   finite <E_1> on Q:", sp.factor(ZE1), "   target 24(2 C_F + 1 - 1/N) =", sp.factor(24 * (2 * CF + 1 - 1 / Nc)))
print("   finite <E_2> on Q:", sp.factor(ZE2), "   target 48(1 - 1/N)        =", sp.factor(48 * (1 - 1 / Nc)))
assert sp.simplify(ZE1 - 24 * (2 * CF + 1 - 1 / Nc)) == 0 and sp.simplify(ZE2 - 48 * (1 - 1 / Nc)) == 0
ok("Z_{E_1Q}^{(1,0)} = 24(2C_F+1-1/N), Z_{E_2Q}^{(1,0)} = 48(1-1/N) reproduced (finite parts, all six classes, colour)")

print("\nV3. Aebischer-Pesut one-loop QCD shifts of Fierz identities, BMU scheme (four distinct quarks)")
# generic-flavour operators O_k (singlet) and Ot_k (crossed) with flavour order (1 2)(3 4).
# 4D Fierz (Dirac) for the exchange 2 <-> 4, with the fermion sign of AP's convention:
#   V_LL[1234] = Vt_LL[1432];  S_LR[1234] = -1/2 Vt_RL[1432];  V_LR[1234] = -2 St_RL[1432]... (tab:SLR)
#   S_LL = -1/2 St_LL - 1/8 Tt_LL ;  T_LL = -6 St_LL + 1/2 Tt_LL   (tab:scalar, tab:tensor)
# shift(O) = L O - F^{-1}-back[ L (F O) ]  expressed in operators with the flavour order of O.
def finite_matrix(scheme):
    R = {}
    for kind, X, Y in (('V', 'L', 'L'), ('V', 'L', 'R'), ('S', 'L', 'R'), ('S', 'R', 'L'), ('V', 'R', 'L'), ('S', 'L', 'L'), ('T', 'L', 'L')):
        ck = ndr_one_loop(kind)
        per = {c: eps_parts(ndr_phys(ck[c], X, Y, scheme))[1] for c in CLASSES}
        res = assemble(per)
        for col in ('O', 'Ot'):
            R[(kind + X + Y, col)] = res[col]
    return R
RB = finite_matrix('BMU')
FIERZ = {'VLL': {'VLL': 1}, 'SLR': {'VRL': -sp.Rational(1, 2)}, 'VRL': {'SLR': -2}, 'VLR': {'SRL': -2}, 'SRL': {'VLR': -sp.Rational(1, 2)},
         'SLL': {'SLL': -sp.Rational(1, 2), 'TLL': -sp.Rational(1, 8)}, 'TLL': {'SLL': -6, 'TLL': sp.Rational(1, 2)}}
flip = {'O': 'Ot', 'Ot': 'O'}
def fierz_vec(vec):      # vec: {(name,col): c} in one flavour order -> other flavour order
    out = {}
    for (nm, col), c in vec.items():
        for nm2, f in FIERZ[nm].items():
            out[(nm2, flip[col])] = sp.simplify(out.get((nm2, flip[col]), 0) + c * f)
    return out
def shift(name, col):
    LO = RB[(name, col)]
    FO = fierz_vec({(name, col): 1})
    LFO = {}
    for k, c in FO.items():
        for kk, cc in RB[k].items():
            LFO[kk] = LFO.get(kk, 0) + c * cc
    back = fierz_vec(LFO)
    keys = set(LO) | set(back)
    return {k: sp.factor(sp.simplify(LO.get(k, 0) - back.get(k, 0))) for k in keys if sp.simplify(LO.get(k, 0) - back.get(k, 0)) != 0}
N = Nc
targets = {
 ('VLL', 'O'): {}, ('SLR', 'O'): {}, ('SLR', 'Ot'): {},
 ('SLL', 'O'): {('SLL', 'O'): -1 / N, ('SLL', 'Ot'): 1, ('TLL', 'O'): (N**2 - 6) / (8 * N), ('TLL', 'Ot'): sp.Rational(5, 8)},
 ('SLL', 'Ot'): {('SLL', 'O'): sp.Rational(1, 2), ('SLL', 'Ot'): (N**2 - 2) / (2 * N), ('TLL', 'O'): sp.Rational(1, 2), ('TLL', 'Ot'): (N**2 - 3) / (4 * N)},
 ('TLL', 'O'): {('SLL', 'O'): (44 - 14 * N**2) / N, ('SLL', 'Ot'): -30, ('TLL', 'O'): 1 / N, ('TLL', 'Ot'): -1},
 ('TLL', 'Ot'): {('SLL', 'O'): -36, ('SLL', 'Ot'): (44 - 8 * N**2) / N, ('TLL', 'O'): -sp.Rational(1, 2), ('TLL', 'Ot'): (2 - N**2) / (2 * N)},
}
allok = True
for (nm, col), tg in targets.items():
    sh = shift(nm, col)
    good = all(sp.simplify(sh.get(k, 0) - tg.get(k, 0)) == 0 for k in set(sh) | set(tg))
    allok &= good
    print(f"   shift[{nm},{col}] =", sh, "  ", "agrees" if good else f"DIFFERS from AP: {tg}")
print("   all AP four-quark vertex shifts reproduced:" , allok)
import json, pickle
pickle.dump({k: v for k, v in RB.items()}, open('ndr_bmu_finite.pkl', 'wb'))
