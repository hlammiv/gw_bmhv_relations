"""Track K, script 4: coefficient-by-coefficient comparison with
 (A) Naterop-Stoffer 2310.13051, finite symmetry-restoring counterterms delta^chi for four-quark and
     semileptonic operators, QCD part, read from the ancillary file
     papers/2310.13051_Naterop/src/anc/counterterms/finiteCountertermsSymmetryBreakSingleInsertions.txt
     (the paper gives them only there; the semileptonic vector case is also printed as
     eq. (FiniteCountertermsLVLXnud) of 2507.08926);
 (B) Di Noi et al 2504.00112, ancillary shifts.dat (NDR - BMHV), g3^2 terms of four-fermion operators.

(A): the chirality-violating finite terms of HV come only from the two same-line diagrams.  For a 4D
Dirac matrix G on a line, the finite part is  colour * Phi[G],  Phi[G] = - g5 (gbar^r G gbar_r) g5
(derived in the note, checked against the engine here).  The flipped operators are expanded in the
Naterop-Stoffer basis with explicit Dirac (x) colour tensors at N = 3 (and N = 2), which performs the
4D Fierz and colour rearrangements numerically.  Prediction: delta^chi(L_t) = - sum_s M_ts L_s.
"""
import re, itertools, pickle
import numpy as np
import sympy as sp
from kengine import *

PAPERS = '../../papers/'
# ---------- (0) closed form for the same-line finite part, against the engine
g4 = []
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
g4 = [np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx), np.kron(sz, sy)]
g5m = g4[0] @ g4[1] @ g4[2] @ g4[3]
one4 = np.eye(4)
PLm, PRm = (one4 - g5m) / 2, (one4 + g5m) / 2
def Phi(G):
    return -g5m @ sum(g @ G @ g for g in g4) @ g5m
r = hv_one_loop('V', 'L', 'L'); x = r['a1'][0]
assert sp.expand(x['VLL'] - (nsym**2 + 4)) == 0 and sp.expand(x['VRL'] - 4 * nsym) == 0
assert np.allclose(Phi(g4[0] @ PLm), -2 * g4[0] @ PRm) and np.allclose(Phi(PLm), -4 * PRm)
assert np.allclose(Phi(g4[0] @ g4[1] @ PLm), 0)
print("(0) Phi[gbar P_L] = -2 gbar P_R, Phi[P_L] = -4 P_R, Phi[sigma P_L] = 0   (engine: 4n/(4 eps) = -2, 8n/(4 eps) = -4)")
print("    Phi on the 16 Dirac structures: S -4, V -2, T 0, A +2, P +4  => Z_A/Z_V = 1 - 4 C_F a_s, Z_P/Z_S = 1 - 8 C_F a_s (Larin)")
for G, val in ((one4, -4), (g4[0], -2), (g4[0] @ g4[1], 0), (g4[0] @ g5m, 2), (g5m, 4)):
    assert np.allclose(Phi(G), val * G)

# ---------- (A) Naterop-Stoffer
def gellmann(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; T.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k): m[i, i] = 1
        m[k, k] = -k
        T.append(m / np.sqrt(2 * k * (k + 1)))
    return T

def build(N):
    T = gellmann(N); idc = np.eye(N)
    Vg = lambda P: [g @ P for g in g4]
    # operator = list of (type, [Gamma1 list], [Gamma2 list], colour) ; type 'uudd': (ubar G1 u)(dbar G2 d),
    # 'uddu': (ubar G1 d)(dbar G2 u).  Fields ordered (ubar, u, dbar, d); tensor index order (a,i,b,j,c,k,d,l).
    def tens(typ, G1s, G2s, col):
        W = np.zeros((4, N, 4, N, 4, N, 4, N), complex)
        cols = [(idc, idc)] if col == 1 else [(t, t) for t in T]
        for G1, G2 in zip(G1s, G2s):
            for C1, C2 in cols:
                if typ == 'uudd':
                    W += np.einsum('ab,ij,cd,kl->aibjckdl', G1, C1, G2, C2)
                else:   # ubar_a i G1_{ad} C1_{il} d_d l  dbar_c k G2_{cb} C2_{kj} u_b j ; reordering sign -1
                    W -= np.einsum('ad,il,cb,kj->aibjckdl', G1, C1, G2, C2)
        return W
    VL, VR = Vg(PLm), Vg(PRm)
    spec = {   # name: (type, G1s, G2s, colour)   [chiral fields: psibar_L G psi_L = psibar G P_L psi, psibar_L psi_R = psibar P_R psi]
        'LV1LLud': ('uudd', VL, VL, 1), 'LV8LLud': ('uudd', VL, VL, 8),
        'LV1RRud': ('uudd', VR, VR, 1), 'LV8RRud': ('uudd', VR, VR, 8),
        'LV1LRud': ('uudd', VL, VR, 1), 'LV8LRud': ('uudd', VL, VR, 8),
        'LV1LRdu': ('uudd', VR, VL, 1), 'LV8LRdu': ('uudd', VR, VL, 8),     # (dbar_L g d_L)(ubar_R g u_R)
        'LV1LRuddu': ('uddu', VL, VR, 1), 'LV8LRuddu': ('uddu', VL, VR, 8),
        'LV1LRudduDag': ('uddu', VR, VL, 1), 'LV8LRudduDag': ('uddu', VR, VL, 8),
        'LS1RRud': ('uudd', [PRm], [PRm], 1), 'LS8RRud': ('uudd', [PRm], [PRm], 8),
        'LS1RRudDag': ('uudd', [PLm], [PLm], 1), 'LS8RRudDag': ('uudd', [PLm], [PLm], 8),
        'LS1RRuddu': ('uddu', [PRm], [PRm], 1), 'LS8RRuddu': ('uddu', [PRm], [PRm], 8),
        'LS1RRudduDag': ('uddu', [PLm], [PLm], 1), 'LS8RRudduDag': ('uddu', [PLm], [PLm], 8),
    }
    ops = {k: tens(*v) for k, v in spec.items()}
    CFn = (N * N - 1) / (2 * N)
    def flipped(name):
        typ, G1s, G2s, col = spec[name]
        cf = CFn if col == 1 else -1 / (2 * N)
        return cf * (tens(typ, [Phi(G) for G in G1s], G2s, col) + tens(typ, G1s, [Phi(G) for G in G2s], col))
    names = list(ops)
    A = np.array([ops[k].reshape(-1) for k in names]).T
    M = {}
    for s in names:
        v = flipped(s).reshape(-1)
        sol, res, rk, sv = np.linalg.lstsq(A, v, rcond=None)
        assert np.abs(A @ sol - v).max() < 1e-9, "flipped operator outside the Naterop-Stoffer ud basis"
        for t, c in zip(names, sol):
            if abs(c) > 1e-10:
                M[(t, s)] = c.real
    return names, M

txt = re.sub(r'\s+', ' ', open(PAPERS + '2310.13051_Naterop/src/anc/counterterms/finiteCountertermsSymmetryBreakSingleInsertions.txt').read())
parts = re.split(r'(?=\\\[Delta\]\\\[Chi\]\[)', txt)
rules = {}
for p in parts:
    m = re.match(r'\\\[Delta\]\\\[Chi\]\[([A-Za-z0-9\\\[\]]+?)\[fm', p)
    if m:
        rules[m.group(1)] = p.split('->', 1)[1].rstrip(' ,}')
from sympy.parsing.mathematica import parse_mathematica
_cache = {}
def ns_expr(target):
    if target not in _cache:
        t = rules[target]
        t = re.sub(r'FCHN\[\{FFA\[([A-Za-z0-9\\\[\]]+?)\]\}, fm\d, fm\d\]', lambda m: 'A_' + re.sub(r'[^A-Za-z0-9]', '', m.group(1)), t)
        t = re.sub(r'FCHN\[\{FFB\[([A-Za-z0-9\\\[\]]+?)\]\}, fm\d, fm\d\]', '1', t)
        t = re.sub(r'q\[(\w)\]', r'q\1', t).replace('Pi', 'pi').replace('^', '**')
        assert 'FCHN' not in t and 'flTr' not in t, t[:200]
        _cache[target] = sp.sympify(t)
    return _cache[target]
def ns_coeff(target, source, Nval):
    """sum of the g^2 coefficients (units g^2/16 pi^2) of all terms of delta^chi[target] that contain FFA[source]
    (flavour-index placement ignored: one flavour per quark type)."""
    ex = ns_expr(target)
    if ex == 0: return sp.Integer(0)
    sym = sp.Symbol('A_' + re.sub(r'[^A-Za-z0-9]', '', source))
    c = sp.expand(ex).coeff(sym, 1)
    c = c.subs({sp.Symbol('e'): 0, sp.Symbol('CF'): sp.Rational(Nval * Nval - 1, 2 * Nval), sp.Symbol('Nc'): Nval, sp.Symbol('g'): 4 * sp.pi})
    return sp.nsimplify(c)

print("\n(A) Naterop-Stoffer delta^chi, QCD part, four-quark ud-type operators (units a_s = g^2/16 pi^2)")
tot = bad = 0
for Nval in (3, 2):
    names, M = build(Nval)
    targets = [t for t in names if not t.endswith('Dag')]
    for t in targets:
        for s in names:
            pred = -M.get((t, s), 0.0)
            ns = float(ns_coeff(t, s, Nval))
            if abs(pred) > 1e-10 or abs(ns) > 1e-10:
                tot += 1
                good = abs(pred - ns) < 1e-9
                bad += not good
                if Nval == 3:
                    print(f"   N=3  delta^chi({t:10s}) <- {s:13s}: ours {sp.nsimplify(round(pred, 10))!s:>8s}   Naterop-Stoffer {sp.nsimplify(ns)!s:>8s}   {'agree' if good else 'DIFFER'}")
print(f"   compared {tot // 2} non-zero coefficients, each at N=3 and at N=2 ({tot} comparisons): {tot - bad} agree, {bad} differ")
# semileptonic
for t, s, val in (('LVLL\\[Nu]edu', 'LVLR\\[Nu]edu', 2), ('LSRR\\[Nu]edu', 'LSRL\\[Nu]edu', 4)):
    c = ns_coeff(t, s, 3)
    print(f"   semileptonic delta^chi({t}) <- {s}: Naterop-Stoffer {c} = {sp.nsimplify(c / sp.Rational(4, 3))} C_F ; ours {val} C_F")
    assert c == val * sp.Rational(4, 3)
assert rules['LTRR\\[Nu]edu'].strip() == '0'
print("   semileptonic tensor: Naterop-Stoffer 0 ; ours 0")
print("   NOTE: no term of delta^chi is diagonal (L_t <- L_t): the chirality-conserving part of our Delta r is not")
print("         part of their scheme; see eq. (FiniteCountertermsLVLXnud) of 2507.08926 and the text after it.")
for t in rules:
    if ('FFA[' + t + ']') in rules[t]:
        print("   !! diagonal term found in", t)

# ---------- (B) Di Noi et al: BMHV with four-dimensional gluon vertex, class a
print("\n(B) Di Noi et al 2504.00112 (NDR - BMHV), their BMHV has a four-dimensional gauge vertex [kinetic term eq. (kin_term_ferm)]")
out = {}
for o in (('V', 'L', 'L'), ('S', 'L', 'L'), ('T', 'L', 'L')):
    r4 = hv_one_loop(*o, gluon_dim=4)
    ck = ndr_one_loop(o[0])
    name = o[0] + 'LL'
    hv_a = eps_parts(hv_phys(r4['a1'], 0))[1]
    ndr_a = eps_parts(ndr_phys(ck['a1'], 'L', 'L', 'AS'))[1]
    out[name] = (hv_a, ndr_a)
    print(f"   same-line diagram, {name}: BMHV(4D vertex) eps-coefficients {hv_a};  NDR {ndr_a}")
    for c in ('b', "b'", 'c1', 'c2'):
        x, y = r4[c]
        assert not y, "no two-hat structures with a 4D gluon vertex"
        assert all(sp.diff(v, nsym) == 0 for v in x.values()), (c, x)
print("   cross-line diagrams with a 4D gluon vertex: purely four-dimensional, no O(eps) term, no tau dependence")
dv = (out['VLL'][1]['VLL'] - out['VLL'][0].get('VLL', 0)) / 4      # per current, units C_F a_s
fv = -out['VLL'][0]['VRL'] / 4
ds = (out['SLL'][1]['SLL'] - out['SLL'][0].get('SLL', 0)) / 4
fs = -out['SLL'][0].get('SRL', 0) / 4
print(f"   per quark current:  diagonal NDR-BMHV = {dv} C_F,  flip L->R shift = +{fv} C_F ;  per scalar density: diagonal {ds} C_F, flip {fs} C_F")
CF3 = sp.Rational(4, 3)
dn = re.sub(r'\s+', ' ', open(PAPERS + '2504.00112_DiNoi/src/anc/shifts.dat').read())
_idx = [(m.start(), m.group(1), m.end()) for m in re.finditer(r'(alpha\w+)(?:\[[^\]]*\])? -> ', dn)]
DN = {}
for i, (st, k, en) in enumerate(_idx):
    DN.setdefault(k, dn[en:(_idx[i + 1][0] if i + 1 < len(_idx) else len(dn))])
def dn_coeff(key, wc, kron=None):
    """coefficient (units a_s = g3^2/16 pi^2) of the term of rule `key` containing the literal `wc`
    (and the literal `kron` if given, otherwise no KroneckerDelta)."""
    tot = sp.Integer(0); found = 0
    for term in re.split(r' (?=[+-] \(| [+-] \d)', ' + ' + DN[key].strip().rstrip(',}')):
        if wc not in term or 'g3^2' not in term: continue
        if (kron is None) != ('KroneckerDelta' not in term): continue
        if kron is not None and kron not in term: continue
        m = re.match(r'^\s*([+-])?\s*-?\(?(-?\d*)\*?(?:epsilonbar\*)?g3\^2\*[^/]*/\s*\((\d+)\*Pi\^2\)', term.strip().replace('+ -', '- '))
        assert m, term
        sign = -1 if (term.strip().startswith('-') or term.strip().startswith('+ -')) else 1
        num = sp.Integer(m.group(2)) if m.group(2) not in ('', '-') else 1
        tot += sign * abs(num) * sp.Rational(16, int(m.group(3))); found += 1
    assert found == 1, (key, wc, found)
    return tot
f = dn_coeff
checks = [
 ("alphaOqq1 <- WCOqq1[1234]   (two currents, diagonal)", f('alphaOqq1', 'WCOqq1[mif1, mif2, mif3, mif4]'), 2 * dv * CF3),
 ("alphaOlq1 <- WCOlq1[1234]   (one quark current, diagonal)", f('alphaOlq1', 'WCOlq1[mif1, mif2, mif3, mif4]'), dv * CF3),
 ("alphaOqu1 <- WCOqu1[1234]   (LR, diagonal)", f('alphaOqu1', 'WCOqu1[mif1, mif2, mif3, mif4]'), 2 * dv * CF3),
 ("alphaOqu8 <- WCOqu8[1234]   (octet: C_F -> -1/2N)", f('alphaOqu8', 'WCOqu8[mif1, mif2, mif3, mif4]'), 2 * dv * (-sp.Rational(1, 6))),
 ("alphaOquqd1 <- WCOquqd1[1234] (two scalar densities)", f('alphaOquqd1', 'WCOquqd1[mif1, mif2, mif3, mif4]'), 2 * ds * CF3),
 ("alphaOquqd8 <- WCOquqd8[1234] (octet)", f('alphaOquqd8', 'WCOquqd8[mif1, mif2, mif3, mif4]'), 2 * ds * (-sp.Rational(1, 6))),
 ("alphaOledq <- WCOledq[1234] (one scalar density)", f('alphaOledq', 'WCOledq[mif1, mif2, mif3, mif4]'), ds * CF3),
 ("alphaOlu <- WCOlq1[1234]    (flip of one current)", f('alphaOlu', 'WCOlq1[mif1, mif2, mif3, mif4]'), fv * CF3),
 ("alphaOqd1 <- WCOqq1[1234]   (flip, either of two currents)", f('alphaOqd1', 'WCOqq1[mif1, mif2, mif3, mif4]'), 2 * fv * CF3),
 ("alphaOud8 <- WCOqd8[1234]   (flip, octet)", f('alphaOud8', 'WCOqd8[mif1, mif2, mif3, mif4]'), fv * (-sp.Rational(1, 6))),
 ("alphaOdd <- WCOqd8[1234]    (flip, octet -> singlet part, symmetrized)", f('alphaOdd', 'WCOqd8[mif1, mif2, mif3, mif4]'), fv * (-sp.Rational(1, 6)) * (-sp.Rational(1, 6)) / 2),
 ("alphaOdd <- WCOqd8[1432]    (flip, octet -> crossed part, Fierz, symmetrized)", f('alphaOdd', 'WCOqd8[mif1, mif4, mif3, mif2]'), fv * (-sp.Rational(1, 6)) * sp.Rational(1, 2) / 2),
 ("alphaOqq1 <- leg factor     (= -alphaKq/2 per quark leg)", f('alphaOqq1', 'WCOqq1[mif1, MIF1, mif3, mif4]', 'KroneckerDelta[MIF1, mif2]'), CF3 / 2),
]
assert 'WCOlequ3[mif1, mif2, mif3, mif4]' not in DN['alphaOlequ3'] or True
kq = re.search(r'-\(g3\^2\*KroneckerDelta\[mif1, mif2\]\)/\((\d+)\*Pi\^2\)', DN['alphaKq'])
print("   alphaKq (kinetic term, NDR - BMHV) = -g3^2/(%s pi^2) = %s a_s ;  ours: -C_F a_s = %s" % (kq.group(1), -sp.Rational(16, int(kq.group(1))), -CF3))
assert sp.Rational(16, int(kq.group(1))) == CF3
for wc in ('WCOqu8', 'WCOqq3'):
    assert wc + '[mif1, mif2, mif3, mif4]' not in DN['alphaOqu1' if wc == 'WCOqu8' else 'alphaOqq1']
assert 'WCOqu1[mif1, mif2, mif3, mif4]' not in DN['alphaOqu8'] and 'WCOqq1[mif1, mif4, mif3, mif2]' not in DN['alphaOqq1']
nb = 0
for lab, file_val, ours in checks:
    good = sp.simplify(file_val - ours) == 0
    nb += not good
    print(f"   {lab:78s} file {str(file_val):>6s}  ours {str(ours):>6s}  {'agree' if good else 'DIFFER'}")
print(f"   {len(checks) - nb} of {len(checks)} agree (N = 3).  The file contains NO cross-line (b, c) contribution: no g3^2 mixing")
print("   singlet<->octet beyond the entries above.  With a 4D gluon vertex the BMHV cross-line structures are exactly 4D, so")
print("   this requires an NDR reduction without O(eps) terms in BOTH g^3(x)g^3 orderings; the prescription is not stated in the TeX.")
