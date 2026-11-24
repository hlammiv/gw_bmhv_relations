"""Track K, script 3 (main): finite one-loop difference between HV(BMHV) and NDR renormalized matrix
elements of four-quark operators on open fermion lines (four distinct flavours: no penguins, no Fierz
identification), for the Dirac structures VLL, VLR, SLR, SLL, TLL and both colour structures.

Conventions.  <O_i>^{(1), finite scheme part} = a_s sum_j r_ij <O_j>^{tree},  a_s = alpha_s/4pi.
  HV : operators strictly 4-dimensional (gbar^mu P_L etc., sigma-bar), d-dimensional gluon vertex and
       propagators (standard BMHV QCD);  evanescent prescription tau:
            sum_{a,b} ghat^a ghat^b G (x) ghat_a ghat_b G' = tau n G (x) G' + E,
       tau = 0 Naterop-Stoffer 2310.13051 (eq. EvanescentFourFermionStructures), tau = 1 antisymmetrized;
       single-hat structures evanescent.  MS-bar poles only; the chirality-violating finite terms are
       listed separately (they are minus the symmetry-restoring counterterms).
  NDR: anticommuting gamma5, d-dimensional operators, BMU Greek identities (rules validated in k1).
       Alternative 'AS': antisymmetrized basis without O(eps) terms.
Delta r = r^HV - r^NDR.  Wilson coefficients: C^NDR = (1 + a_s Delta r^T) C^HV.
"""
import pickle
import sympy as sp
from kengine import *

OPS = [('V', 'L', 'L'), ('V', 'L', 'R'), ('S', 'L', 'R'), ('S', 'L', 'L'), ('T', 'L', 'L')]
nm = lambda o: o[0] + o[1] + o[2]
cons = lambda o: {'VLL': ['VLL'], 'VLR': ['VLR', 'SLR'], 'SLR': ['SLR', 'VLR'], 'SLL': ['SLL', 'TLL'], 'TLL': ['SLL', 'TLL']}[nm(o)]

HV, HVpole, NDR, NDRpole, NDRAS = {}, {}, {}, {}, {}
for o in OPS:
    r = hv_one_loop(*o)
    per0, per1 = {}, {}
    for c in CLASSES:
        per0[c], per1[c] = eps_parts(hv_phys(r[c]))
    a0, a1 = assemble(per0), assemble(per1)
    ck = ndr_one_loop(o[0])
    q0, q1, s1 = {}, {}, {}
    for c in CLASSES:
        q0[c], q1[c] = eps_parts(ndr_phys(ck[c], o[1], o[2], 'BMU'))
        s1[c] = eps_parts(ndr_phys(ck[c], o[1], o[2], 'AS'))[1]
    b0, b1, bs = assemble(q0), assemble(q1), assemble(s1)
    for col in ('O', 'Ot'):
        HV[(nm(o), col)] = a1[col]; HVpole[(nm(o), col)] = a0[col]
        NDR[(nm(o), col)] = b1[col]; NDRpole[(nm(o), col)] = b0[col]; NDRAS[(nm(o), col)] = bs[col]

print("1. Pole parts (vertex diagrams, Feynman gauge): HV == NDR, chirality conserving")
for k in HV:
    assert set(HVpole[k]) == set(NDRpole[k]) and all(sp.simplify(HVpole[k][x] - NDRpole[k][x]) == 0 for x in HVpole[k]), k
    assert tau not in sp.Add(*HVpole[k].values()).free_symbols
print("   [ok] identical in both schemes for all ten operators, tau independent")
# LO ADM blocks: gamma0 = -2 (pole - 2 C_F)  [four legs, Z_q = 1 - C_F a_s/eps]
def block(names, table, sub=None):
    idx = [(n, c) for n in names for c in ('O', 'Ot')]
    M = sp.zeros(len(idx), len(idx))
    for i, a in enumerate(idx):
        for j, b in enumerate(idx):
            v = sp.sympify(table[a].get(b, 0))
            M[i, j] = sp.factor(sp.simplify(v.subs(sub) if sub else v))
    return idx, M
for names in (['VLL'], ['VLR', 'SLR'], ['SLL', 'TLL']):
    idx, P = block(names, HVpole)
    g0 = sp.simplify(-2 * (P - 2 * CF * sp.eye(len(idx))))
    print("   gamma^(0)", idx, "=", g0.tolist())
idx, P = block(['VLL'], HVpole)
assert sp.simplify(-2 * (P - 2 * CF * sp.eye(2)) - sp.Matrix([[-6 / Nc, 6], [6, -6 / Nc]])) == sp.zeros(2, 2)
print("   [ok] VLL block = [[-6/N, 6],[6, -6/N]] (the only LO anomalous dimension checked against a source: Track D / HN)")

print("\n2. Chirality-violating finite terms of HV (sum over the two same-line diagrams; tau independent)")
viol = {}
for k in HV:
    v = {x: c for x, c in HV[k].items() if x[0] not in cons((k[0][0], k[0][1], k[0][2]))}
    viol[k] = v
    assert tau not in sp.Add(*v.values(), 0).free_symbols if v else True
    print(f"   <{k[0]},{k[1]}> contains", v if v else "none")

print("\n3. Chirality-conserving finite difference  Delta r = r^HV(tau) - r^NDR(BMU)")
DEL = {}
for k in HV:
    keys = [x for x in set(HV[k]) | set(NDR[k]) if x[0] in cons((k[0][0], k[0][1], k[0][2]))]
    DEL[k] = {x: sp.factor(sp.simplify(HV[k].get(x, 0) - NDR[k].get(x, 0))) for x in keys}
    DEL[k] = {x: c for x, c in DEL[k].items() if c != 0}
for names in (['VLL'], ['VLR', 'SLR'], ['SLL', 'TLL']):
    for t_, lab in ((0, 'tau=0 (Naterop-Stoffer)'), (1, 'tau=1 (antisymmetrized)')):
        idx, M = block(names, DEL, {tau: t_})
        print(f"   {lab}: rows/cols {idx}")
        for i in range(M.rows):
            print("      ", [str(x) for x in M.row(i)])
    idx, M = block(names, DEL)
    dM = sp.simplify(sp.diff(M, tau))
    print("      d(Delta r)/d tau =", [[str(sp.factor(x)) for x in dM.row(i)] for i in range(dM.rows)])

print("\n4. Decomposition of Delta r (VLL sector) and Track D's numbers")
# gamma5 placement only: HV versus 'NDR with the same cross-line prescription' = class a only
idx, M = block(['VLL'], DEL)
A = sp.Matrix([[-(-4 * CF), 0], [2, -2 / Nc]])      # minus Track D: <Q>^GW - <Q>^HV = -4CF Q2 ; -2(Q2 - Q1/N)
print("   class-a part of r^HV - r^NDR on (Q2=O, Q1=Ot):  [[4 C_F, 0], [2, -2/N]]   (Track D: <Q2>^GW-<Q2>^HV = -4C_F a_s Q2,")
print("        <Q1>^GW-<Q1>^HV = -2 a_s (Q2 - Q1/N))")
rest = sp.simplify(M - A)
print("   remainder (cross-line classes b, c; evanescent prescription only):", [[str(sp.factor(x)) for x in rest.row(i)] for i in range(2)])
# check that remainder is what Herrlich-Nierste eq. (depma) gives: D.(a'-a) with D = pole coefficient of the
# structure and a = O(eps) coefficient:  HV: 16 + tau n, 4 + (2-tau) n ; BMU: 16 + 2n, 4 + 4n  (n = -2 eps)
db = -2 * (tau - 2); dc = -2 * ((2 - tau) - 4)          # differences of the eps-coefficients, classes b and c
hn_O = {'Ot': sp.Rational(1, 4) * (-2 * db + 2 * dc) / 2, 'O': -sp.Rational(1, 4) * (-2 * db + 2 * dc) / (2 * Nc)}
hn_Ot = {'O': sp.Rational(1, 4) * (-2 * db) / 2, 'Ot': -sp.Rational(1, 4) * (-2 * db) / (2 * Nc) + CF * sp.Rational(1, 4) * 2 * dc}
HNm = sp.Matrix([[hn_O['O'], hn_O['Ot']], [hn_Ot['O'], hn_Ot['Ot']]])
assert sp.simplify(rest - HNm) == sp.zeros(2, 2)
print("   [ok] remainder = Herrlich-Nierste eq. (depma): D.(a'-a), with a_b = -2 tau, a_c = -2(2-tau) (HV) and -4, -8 (BMU)")
# Fierz symmetry: Q+- = (O +- Ot)/2
T = sp.Matrix([[1, 1], [1, -1]]) / 2
for lab, tab, sub in (('HV tau=0', HV, {tau: 0}), ('HV tau=1', HV, {tau: 1}), ('HV tau=2', HV, {tau: 2}), ('NDR BMU', NDR, None), ('NDR AS', NDRAS, None)):
    idx, R = block(['VLL'], tab, sub)
    Rpm = sp.simplify(T * R * T.inv())
    print(f"   {lab:9s}: finite r in the (Q+, Q-) basis = {[[str(sp.factor(x)) for x in Rpm.row(i)] for i in range(2)]}")

print("\n5. Same for the antisymmetrized NDR prescription:  r^HV(tau=1) - r^NDR(AS)  (pure gamma5 effect)")
for names in (['VLL'], ['VLR', 'SLR'], ['SLL', 'TLL']):
    D2 = {}
    for k in HV:
        keys = [x for x in set(HV[k]) | set(NDRAS[k]) if x[0] in cons((k[0][0], k[0][1], k[0][2]))]
        D2[k] = {x: sp.simplify(sp.sympify(HV[k].get(x, 0) - NDRAS[k].get(x, 0)).subs(tau, 1)) for x in keys}
    idx, M = block(names, D2)
    print("   ", idx); [print("      ", [str(sp.factor(x)) for x in M.row(i)]) for i in range(M.rows)]

print("\n6. Delta F = 2 basis (BMU: colour-singlet VLL, VLR, SLR, SLL, TLL), Fierz-evanescent operators")
print("   E_F = Ot - F.O renormalized to zero in both schemes;  Delta r_5 = Delta r_{O->O} + Delta r_{O->Ot} F")
F = {'VLL': {'VLL': 1}, 'VLR': {'SLR': -2}, 'SLR': {'VLR': -sp.Rational(1, 2)},
     'SLL': {'SLL': -sp.Rational(1, 2), 'TLL': -sp.Rational(1, 8)}, 'TLL': {'SLL': -6, 'TLL': sp.Rational(1, 2)}}
order = ['VLL', 'VLR', 'SLR', 'SLL', 'TLL']
def five(table, sub):
    M = sp.zeros(5, 5)
    for i, a in enumerate(order):
        for (b, col), v in table[(a, 'O')].items():
            if b not in order: continue
            v = sp.sympify(v).subs(sub) if sub else sp.sympify(v)
            if col == 'O':
                M[i, order.index(b)] += v
            else:
                for b2, f in F[b].items():
                    M[i, order.index(b2)] += v * f
    return sp.simplify(M)
for t_ in (0, 1):
    M5 = five(DEL, {tau: t_})
    print(f"   tau={t_}:  Delta r_5 (rows/cols {order}) =")
    for i in range(5):
        print("      ", [str(sp.factor(x)) for x in M5.row(i)])
    print("      at N=3:", [[str(x) for x in M5.subs(Nc, 3).row(i)] for i in range(5)])
M5 = five(DEL, None)
print("   B_K operator (VLL):  r^HV - r^NDR(BMU) =", sp.factor(M5[0, 0]), " ; N=3:", [str(M5[0, 0].subs({Nc: 3, tau: t})) for t in (0, 1)], "(tau=0,1)")

print("\n7. Test of 4(b): which entries do evanescent prescriptions touch?")
names_all = set()
for k in HV:
    for scheme, tab in (('HV', HV), ('NDR', NDR), ('NDRAS', NDRAS)):
        for (b, col), v in tab[k].items():
            dep = sp.diff(v, tau) != 0 if scheme == 'HV' else True
            if scheme == 'HV' and dep:
                assert b in cons((k[0][0], k[0][1], k[0][2])), (k, b)
    for (b, col) in set(NDR[k]) | set(NDRAS[k]):
        assert b in cons((k[0][0], k[0][1], k[0][2])), (k, b)
print("   [ok] every prescription-dependent entry (tau in HV; BMU versus AS in NDR) connects operators with the same")
print("        chirality content: VLL<->VLL, {VLR,SLR}, {SLL,TLL}.  No prescription generates VLL<->VLR, VLL<->SLL etc.")
print("        The only chirality-changing finite terms are the tau-independent same-line terms of item 2.")

print("\n8. Operator-form test (referee M1): Delta I = 3/2 operator with one term in its 4D-equivalent Fierzed form")
print("   Q32  = (sd)(uu) + (su)(ud) - (sd)(dd)   [singlet currents];   Q32' : (su)(ud) -> (s_a d_b)(u_b u_a)")
print("   <Q32'> - <Q32> = <Ot[1432]> - <O[1234]>, tree-level 4D Fierz O[1432] = Ot[1234], Ot[1432] = O[1234];")
print("   Q+- = (O +- Ot)/2 in the (su)(ud) topology; Q- is pure (8,1), Delta I = 1/2")
for lab, tab, sub in (('HV tau=0', HV, {tau: 0}), ('HV tau=1', HV, {tau: 1}), ('HV tau=2', HV, {tau: 2}), ('NDR BMU', NDR, None), ('NDR AS', NDRAS, None)):
    idx, R = block(['VLL'], tab, sub)
    dO = R[1, 1] - R[0, 0]; dOt = R[1, 0] - R[0, 1]           # coefficients of O and Ot in the difference
    cp, cm = sp.factor(sp.simplify(dO + dOt)), sp.factor(sp.simplify(dO - dOt))
    Rpm = sp.simplify(T * R * T.inv())
    assert sp.simplify(cp + 2 * Rpm[1, 0]) == 0 and sp.simplify(cm + 2 * Rpm[0, 1]) == 0
    print(f"   {lab:9s}: coefficient of Q+ = {cp} ,  of Q- [(8,1)] = {cm}   (= -2 r_-+ , -2 r_+-)")
    # flavour-projected operator with ONE colour structure: O[1234] + O[1432] -> (r_OO + r_OOt)(O + Ot): no Q- for any scheme
idx, R = block(['VLL'], HV)
print("   flavour-projected, single colour structure (argument, not a check): <O[1234] + O[1432]> = (r_OO + r_OOt)(O + Ot), no (8,1) part")
print("\n9. Full differences behind Track D's numbers:  <Q_i>^NDR(BMU) - <Q_i>^HV(tau), (Q2, Q1) = (O, Ot)")
idx, M = block(['VLL'], DEL)
for i, nmq in enumerate(('Q2', 'Q1')):
    print(f"   {nmq}: {sp.factor(-M[i, 0])} Q2 + {sp.factor(-M[i, 1])} Q1 ;  tau=0: {sp.factor(-M[i, 0].subs(tau, 0))} Q2 + {sp.factor(-M[i, 1].subs(tau, 0))} Q1")
print("   B_K: Delta r_VLL - 4 C_F =", sp.factor(sp.simplify(M5[0, 0] - 4 * CF)), " (cross-line; vanishes at tau=0 only in the sum of the four diagrams)")
pickle.dump({'HV': HV, 'NDR': NDR, 'NDRAS': NDRAS, 'DEL': DEL, 'viol': viol}, open('k3_results.pkl', 'wb'))
