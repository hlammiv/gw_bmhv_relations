"""J10 (1): independent recomputation of the chirality-conserving one-loop finite matrix
Delta r = r^HV(tau) - r^NDR(BMU) for VLL, VLR, SLR, SLL/TLL (and parity partners), Delta r_5,
comparison with calc/trackK/k3_output.txt and with the literature (Buras-Weisz; Buras-Jamin-
Lautenbacher-Weisz hep-ph/9211304 eqs. (3.8), (3.9)), Fierz-covariance tests.

Conventions as Track K: <O_i>^(1)_scheme = a_s r_ij <O_j>^tree, rows = operator renormalized,
diagram (structure (c0 + c1 eps) x tree) contributes colour x s x c1/4; s = + for a1, a2, c1, c2,
- for b, bp.  HV: tau = coefficient of n in the same-order two-hat structure (2310.13051: tau = 0).
"""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from k2engine import (hv_coeffs, ndr_sameline_factor, GREEK, RANK, colour_rules, decompose4,
                      B4, B4names, kron, rat, g4, PL4, PR4, eta4, sigma)

OUT = []
def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s); OUT.append(s)

SIGN = {'a1': 1, 'a2': 1, 'b': -1, 'bp': -1, 'c1': 1, 'c2': 1}
DIAGS = ['a1', 'a2', 'b', 'bp', 'c1', 'c2']
SECTORS = [('V', 'LL'), ('V', 'LR'), ('S', 'LR'), ('S', 'LL'), ('T', 'LL'),
           ('V', 'RR'), ('V', 'RL'), ('S', 'RL'), ('S', 'RR'), ('T', 'RR')]
name = lambda k, c: k + c
conj = lambda c: ''.join({'L': 'R', 'R': 'L'}[x] for x in c)

# ------------------------------------------------------------------ 1. HV structures (tau = 1)
say('1. HV structures from explicit D0 = 4..10 Clifford algebra, partial trace over hat spaces (tau = 1)')
HV = {}
for kind, chir in SECTORS:
    for dg in DIAGS:
        HV[(kind, chir, dg)] = hv_coeffs(dg, kind, chir)
for kind, chir in SECTORS[:5]:
    say('  ', name(kind, chir), {dg: {k: tuple(str(x) for x in v) for k, v in HV[(kind, chir, dg)].items()} for dg in DIAGS})

# checks: b == bp, c1 == c2 in HV; cross-line n-coefficient = (+1 for b, +1 for c) x tree; no other n-term
tree = lambda kind, chir: name(kind, chir)
for kind, chir in SECTORS:
    t = tree(kind, chir)
    assert HV[(kind, chir, 'b')] == HV[(kind, chir, 'bp')]
    assert HV[(kind, chir, 'c1')] == HV[(kind, chir, 'c2')]
    for dg in ('b', 'c1'):
        for k, (c0, c1, c2) in HV[(kind, chir, dg)].items():
            assert c1 == (1 if k == t else 0), (kind, chir, dg, k, c1)
say('  [ok] cross-line: n-coefficient = 1 x tree for b, bp, c1, c2 in every sector (tau = 1 reading);')
say('       no other n-dependence: single-hat structures have no 4D part; b = bp, c1 = c2 exactly')

# ------------------------------------------------------------------ 2. NDR (BMU) structures and 4D cross-check
say('\n2. NDR: same-line exact in D0 dims; cross-line = Greek identities (2208.10513 app:greek, constants 1)')
NDRsl = {k: ndr_sameline_factor(RANK[k]) for k in 'SVT'}
say('   same-line factor (d-2k)^2 as polynomial in n:', {k: tuple(str(x) for x in v) for k, v in NDRsl.items()})
for kind in 'SVT':
    k = RANK[kind]
    assert NDRsl[kind] == (Fr((4 - 2 * k) ** 2), Fr(2 * (4 - 2 * k)), Fr(1))
# Greek O(eps^0) must equal the exact 4D structure (n = 0 coefficient of HV); also for parity partners
for (kind, chir), g in GREEK.items():
    for dg, key in (('bp', 'same'), ('c2', 'rev'), ('b', 'same'), ('c1', 'rev')):
        h0 = {k: v[0] for k, v in HV[(kind, chir, dg)].items() if v[0] != 0}
        gr = {k: Fr(v[0]) for k, v in g[key].items() if v[0] != 0}
        assert h0 == gr, (kind, chir, dg, h0, gr)
say('  [ok] 4D limits of the Greek identities = exact 4D structures (all five sectors, all four cross diagrams)')
# exact d-dim sum rules: same + rev for V and S sectors (prescription-independent)
for (kind, chir), g in GREEK.items():
    tot = {}
    for key in ('same', 'rev'):
        for k, (A, Bc) in g[key].items():
            a0, a1 = tot.get(k, (0, 0)); tot[k] = (a0 + A, a1 + Bc)
    tot = {k: v for k, v in tot.items() if v != (0, 0)}
    if kind == 'V':
        assert tot == {name(kind, chir): (20, -12)}, tot      # (6d-4) V
    if kind == 'S' and chir == 'LL':
        assert tot == {'SLL': (8, -4)}, tot                    # 2d S
    if kind == 'S' and chir == 'LR':
        # (1-g5) g g x (1+g5) g g + (1-g5) g_n g_m x g^m g^n (1+g5) = 2 d S
        assert tot == {'SLR': (8, -4)}, tot
say('  [ok] Greek identities obey the exact d-dimensional sum rules  same + rev = (6d-4) V, 2d S')


def ndr_cross(kind, chir, dg):
    """eps-coefficient map {basis: B} of NDR(BMU) cross-line structure"""
    key = 'same' if dg in ('b', 'bp') else 'rev'
    if (kind, chir) in GREEK:
        return {k: Fr(v[1]) for k, v in GREEK[(kind, chir)][key].items()}
    # parity partner: same numbers with L <-> R in the basis names
    g = GREEK[(kind, conj(chir))][key]
    out = {}
    for k, v in g.items():
        out[k[0] + conj(k[1:])] = Fr(v[1])
    return out


def hv_eps(kind, chir, dg, tau):
    """eps-coefficient map of HV structure: n = -2 eps -> eps-coeff = -2 c1, plus tau shift"""
    out = {}
    for k, (c0, c1, c2) in HV[(kind, chir, dg)].items():
        if c1 != 0:
            out[k] = -2 * c1
    t = tree(kind, chir)
    if dg in ('b', 'bp'):
        out[t] = out.get(t, 0) - 2 * (tau - 1)    # same order: tau n
    elif dg in ('c1', 'c2'):
        out[t] = out.get(t, 0) + 2 * (tau - 1)    # reversed: (2 - tau) n
    return out


def ndr_eps(kind, chir, dg):
    if dg in ('a1', 'a2'):
        c1 = NDRsl[kind][1]
        return {tree(kind, chir): -2 * c1}
    return ndr_cross(kind, chir, dg)


# ------------------------------------------------------------------ 3. assemble r and Delta r
def rmat(scheme, N, tau=None):
    """r^scheme as dict (row, col) -> Fraction, rows/cols = (basisname, 'O'|'Ot');
    chirality-conserving and chirality-violating entries both kept"""
    col = colour_rules(N)
    r = {}
    for kind, chir in SECTORS:
        for row in ('O', 'Ot'):
            for dg in DIAGS:
                e = hv_eps(kind, chir, dg, tau) if scheme == 'HV' else ndr_eps(kind, chir, dg)
                cO, cOt = col[(row, dg)]
                for k, v in e.items():
                    for cc, cn in ((cO, 'O'), (cOt, 'Ot')):
                        if abs(cc) < 1e-12:
                            continue
                        key = ((tree(kind, chir), row), (k, cn))
                        r[key] = r.get(key, 0) + SIGN[dg] * Fr(v) / 4 * rat(complex(cc))
    return {k: v for k, v in r.items() if v != 0}


def chiral_content(nm):
    return nm[1:] if nm[0] != 'T' else nm[1:]


def block(r, names):
    idx = [(n, c) for n in names for c in ('O', 'Ot')]
    return [[r.get((a, b), Fr(0)) for b in idx] for a in idx], idx


Nsym = sp.Symbol('N')
TRACKK = {  # calc/trackK/k3_output.txt item 3 (tau = 0, 1) and item 6 (Delta r_5)
    (0, ('VLL',)): [['2*(N - 1)*(N + 1)/N', '0'], ['1', '(N**2 - 2)/N']],
    (1, ('VLL',)): [['(2*N**2 - 3)/N', '1'], ['3/2', '3*(N**2 - 2)/(2*N)']],
    (0, ('VLR', 'SLR')): [['2*(N**2 - 3)/N', '4', '0', '0'], ['3', '3*(N**2 - 2)/N', '0', '0'],
                          ['0', '0', '2*(2*N**2 - 3)/N', '2'], ['0', '0', '5', '(N**2 - 6)/N']],
    (1, ('VLR', 'SLR')): [['(2*N**2 - 7)/N', '5', '0', '0'], ['7/2', '7*(N**2 - 2)/(2*N)', '0', '0'],
                          ['0', '0', '(4*N**2 - 7)/N', '3'], ['0', '0', '11/2', '(3*N**2 - 14)/(2*N)']],
    (0, ('SLL', 'TLL')): [['(4*N**2 - 3)/N', '-1', '0', '0'], ['7/2', '-(N**2 + 6)/(2*N)', '0', '0'],
                          ['-40/N', '40', '-1/N', '1'], ['20', '20*(N**2 - 2)/N', '-3/2', '(5*N**2 - 2)/(2*N)']],
    (1, ('SLL', 'TLL')): [['4*(N - 1)*(N + 1)/N', '0', '0', '0'], ['4', '-4/N', '0', '0'],
                          ['-40/N', '40', '-2/N', '2'], ['20', '20*(N**2 - 2)/N', '-1', '(3*N**2 - 2)/N']],
}
TRACKK_R5 = {
    0: [['2*(N - 1)*(N + 1)/N', '0', '0', '0', '0'], ['0', '2*(N**2 - 3)/N', '-8', '0', '0'],
        ['0', '-1', '2*(2*N**2 - 3)/N', '0', '0'], ['0', '0', '0', '(8*N**2 + N - 6)/(2*N)', '1/8'],
        ['0', '0', '0', '-2*(13*N + 20)/N', '-(9*N + 2)/(2*N)']],
    1: [['(N - 1)*(2*N + 3)/N', '0', '0', '0', '0'], ['0', '(2*N**2 - 7)/N', '-10', '0', '0'],
        ['0', '-3/2', '(4*N**2 - 7)/N', '0', '0'], ['0', '0', '0', '4*(N - 1)*(N + 1)/N', '0'],
        ['0', '0', '0', '-8*(4*N + 5)/N', '-2*(2*N + 1)/N']],
}


def symfit(vals):
    """vals: dict N -> Fraction ; fit a + b N + c/N + e N^2 (+ f/N^2 ...) exactly and check"""
    Ns = sorted(vals)
    basis = [1, Nsym, 1 / Nsym, Nsym ** 2, 1 / Nsym ** 2]
    M = sp.Matrix([[sp.nsimplify(b.subs(Nsym, n)) if hasattr(b, 'subs') else 1 for b in basis] for n in Ns[:5]])
    y = sp.Matrix([sp.Rational(vals[n].numerator, vals[n].denominator) for n in Ns[:5]])
    c = M.LUsolve(y)
    expr = sp.simplify(sum(ci * b for ci, b in zip(c, basis)))
    for n in Ns[5:]:
        assert sp.simplify(expr.subs(Nsym, n) - sp.Rational(vals[n].numerator, vals[n].denominator)) == 0
    return sp.factor(expr)


NS = [2, 3, 4, 5, 6, 7, 8]
say('\n3. Delta r = r^HV(tau) - r^NDR(BMU), chirality-conserving blocks, symbolic N from N = 2..8 (two held out)')
R = {}
FLIPS = {}
CBLK = {}
for i, g in enumerate([('VLL',), ('VRR',), ('VLR', 'SLR'), ('VRL', 'SRL'), ('SLL', 'TLL'), ('SRR', 'TRR')]):
    for n_ in g:
        CBLK[n_] = i
for N in NS:
    nd = rmat('NDR', N)
    for tau in (0, 1, 2):
        hv = rmat('HV', N, tau)
        R[(N, tau)] = {k: hv.get(k, 0) - nd.get(k, 0) for k in set(hv) | set(nd)}
        R[(N, tau)] = {k: v for k, v in R[(N, tau)].items() if v != 0}
        # keep the chirality-conserving part only (the flips are what delta^chi removes; Track K's
        # Delta r and Delta r_5 are defined without them); flips stored separately
        FLIPS[(N, tau)] = {k: v for k, v in R[(N, tau)].items() if CBLK[k[0][0]] != CBLK[k[1][0]]}
        R[(N, tau)] = {k: v for k, v in R[(N, tau)].items() if CBLK[k[0][0]] == CBLK[k[1][0]]}

SYM = {}
for tau in (0, 1, 2):
    for names in (('VLL',), ('VLR', 'SLR'), ('SLL', 'TLL'), ('VRR',), ('VRL', 'SRL'), ('SRR', 'TRR')):
        idx = [(n, c) for n in names for c in ('O', 'Ot')]
        M = [[symfit({N: R[(N, tau)].get((a, b), Fr(0)) for N in NS}) for b in idx] for a in idx]
        SYM[(tau, names)] = M
        if names[0][1] == 'L' or names == ('VLR', 'SLR'):
            say('  tau=%d %s rows/cols %s' % (tau, names, idx))
            for row in M:
                say('      ', [str(x) for x in row])
# parity
for tau in (0, 1, 2):
    for a, b in ((('VLL',), ('VRR',)), (('VLR', 'SLR'), ('VRL', 'SRL')), (('SLL', 'TLL'), ('SRR', 'TRR'))):
        assert all(sp.simplify(x - y) == 0 for r1, r2 in zip(SYM[(tau, a)], SYM[(tau, b)]) for x, y in zip(r1, r2))
say('  [ok] parity partners (VRR, VRL/SRL, SRR/TRR) give identical blocks')
# no prescription-dependent entry between sectors of different chirality content
groups = [{'VLL'}, {'VRR'}, {'VLR', 'SRL'}, {'VRL', 'SLR'}, {'SLL', 'TLL'}, {'SRR', 'TRR'}]
gof = {n: i for i, g in enumerate(groups) for n in g}
# chirality-violating entries: tau independent and only from same-line diagrams
for N in NS:
    assert FLIPS[(N, 0)] == FLIPS[(N, 1)] == FLIPS[(N, 2)] and len(FLIPS[(N, 0)]) > 0
say('   chirality-flip entries (removed from Delta r; N=3):', {'%s%s->%s%s' % (a[0], a[1], b[0], b[1]): str(v) for (a, b), v in sorted(FLIPS[(3, 0)].items()) if a[0] in ('VLL', 'VLR', 'SLR', 'SLL', 'TLL')})
say('  [ok] all off-block (chirality-flipping) entries are tau independent (same-line flips only)')

say('\n   comparison with calc/trackK/k3_output.txt (single-code values)')
allok = True
for (tau, names), M in TRACKK.items():
    mine = SYM[(tau, names)]
    ok = all(sp.simplify(sp.sympify(t, locals={'N': Nsym}) - m) == 0 for rt, rm in zip(M, mine) for t, m in zip(rt, rm))
    allok &= ok
    say('   tau=%d %-14s %s' % (tau, names, 'AGREE' if ok else 'DISAGREE'))
dtau = [[sp.simplify(SYM[(1, n)][i][j] - SYM[(0, n)][i][j]) for j in range(2)] for i in range(2) for n in [('VLL',)]]
say('   d Delta r/d tau (VLL block):', [[str(x) for x in r] for r in dtau])
for names in (('VLL',), ('VLR', 'SLR'), ('SLL', 'TLL')):
    for tau in (1, 2):
        dd = [[sp.simplify(SYM[(tau, names)][i][j] - SYM[(0, names)][i][j]) / tau for j in range(len(SYM[(0, names)]))]
              for i in range(len(SYM[(0, names)]))]
        base = [['-1/N', '1'], ['1/2', '(N**2 - 2)/(2*N)']]
        nb = len(names)
        for bi in range(nb):
            for i in range(2):
                for j in range(2):
                    assert sp.simplify(dd[2 * bi + i][2 * bi + j] - sp.sympify(base[i][j], locals={'N': Nsym})) == 0
        for bi in range(nb):
            for bj in range(nb):
                if bi != bj:
                    assert all(dd[2 * bi + i][2 * bj + j] == 0 for i in range(2) for j in range(2))
say('  [ok] Delta r is linear in tau with the same 2x2 derivative block [[-1/N,1],[1/2,(N^2-2)/2N]] for every Dirac structure')

# ------------------------------------------------------------------ 4. literature
say('\n4. Literature, HV = tau = 2 (Buras-Weisz single-trace projection; BJLW eqs. (4.3), (4.10), (4.11))')
# BJLW hep-ph/9211304 eq. (3.8): (Q1, Q2) = (Ot, O) VLL ; eq. (3.9): (Q5, Q6) = (O, Ot) VLR
N = Nsym
bjlw38 = sp.Matrix([[2 * N - 4 / N, 2], [2, 2 * N - 4 / N]])
bjlw39 = sp.Matrix([[2 * N - 8 / N, 6], [4, 4 * N - 8 / N]])
V = sp.Matrix(SYM[(2, ('VLL',))])
P = sp.Matrix([[0, 1], [1, 0]])
ok38 = sp.simplify(P * V * P - bjlw38) == sp.zeros(2)
VLR2 = sp.Matrix(SYM[(2, ('VLR', 'SLR'))])[0:2, 0:2]
ok39 = sp.simplify(VLR2 - bjlw39) == sp.zeros(2)
say('   BJLW (3.8) VLL  (Q1,Q2)=(Ot,O): %s   mine tau=2: %s' % ('AGREE' if ok38 else 'DISAGREE', (P * V * P).tolist()))
say('   BJLW (3.9) VLR  (Q5,Q6)=(O,Ot): %s   mine tau=2: %s' % ('AGREE' if ok39 else 'DISAGREE', VLR2.tolist()))
# Buras-Weisz B_pm: Delta r_pm(tau=2) - 4 C_F = +-2(N-+1)/N  (B^NDR - B^HV = +-4(N-+1)/2N)
CF = (N ** 2 - 1) / (2 * N)
rp = sp.simplify(V[0, 0] + V[0, 1]); rm = sp.simplify(V[0, 0] - V[0, 1])
say('   Buras-Weisz: Delta r_+ - 4C_F =', sp.factor(rp - 4 * CF), ', Delta r_- - 4C_F =', sp.factor(rm - 4 * CF),
    ' (expected 2(N-1)/N, -2(N+1)/N)')
assert sp.simplify(rp - 4 * CF - 2 * (N - 1) / N) == 0 and sp.simplify(rm - 4 * CF + 2 * (N + 1) / N) == 0

# ------------------------------------------------------------------ 5. Fierz
say('\n5. Fierz covariance of Delta r (4D Fierz of four distinct flavours, Fermi sign included)')


def fierz_coeffs(A, Bm):
    """(A)_ab (B)_cd = sum F_kl (G_k)_ad (G_l)_cb ; returns decomposition dict"""
    T = kron(A, Bm).reshape(4, 4, 4, 4)          # [a, c, b, d]
    X = T.transpose(0, 1, 3, 2).reshape(16, 16)  # rows (a,c), cols (d,b)
    return decompose4(X)


def fierz_of_basis(nm):
    """basis element (contracted, 16x16): (A)_ab (B)_cd -> rows (a,c), cols (d,b);
    O[1234] = - sum F O'[1432] (Fermi sign)"""
    T = B4[nm].reshape(4, 4, 4, 4)               # [a, c, b, d]
    X = T.transpose(0, 1, 3, 2).reshape(16, 16)  # [(a,c),(d,b)]
    return {k: -rat(complex(v)) for k, v in decompose4(X).items() if abs(v) > 1e-10}


FZ = {nm: fierz_of_basis(nm) for nm in B4names}
say('   O_X[1234] = sum_Y F_XY O_Y[1432] (colour singlet -> colour crossed):')
for nm in ('VLL', 'VLR', 'SLR', 'SLL', 'TLL'):
    say('     ', nm, '->', {k: str(v) for k, v in FZ[nm].items()})
# Phi on (basis x colour): O_X[1234] = sum F_XY Ot_Y[1432] ; Ot_X[1234] = sum F_XY O_Y[1432]
idx_all = [(n, c) for n in B4names for c in ('O', 'Ot')]
Phi = sp.zeros(len(idx_all))
for i, (n, c) in enumerate(idx_all):
    for m, v in FZ[n].items():
        j = idx_all.index((m, 'Ot' if c == 'O' else 'O'))
        Phi[i, j] = sp.Rational(v.numerator, v.denominator)
assert sp.simplify(Phi * Phi - sp.eye(len(idx_all))) == sp.zeros(len(idx_all))


def full_matrix(Rd):
    M = sp.zeros(len(idx_all))
    for (a, b), v in Rd.items():
        M[idx_all.index(a), idx_all.index(b)] = sp.Rational(v.numerator, v.denominator)
    return M


for N_ in (3,):
    for tau in (0, 1, 2):
        Dm = full_matrix(R[(N_, tau)])
        Cm = sp.simplify(Phi * Dm - Dm * Phi)
        blocks = {}
        for grp in (('VLL',), ('VLR', 'SRL'), ('SLL', 'TLL')):
            ii = [idx_all.index((n, c)) for n in grp for c in ('O', 'Ot')]
            blocks[grp] = all(Cm[i, j] == 0 for i in ii for j in range(len(idx_all)))
        say('   N=3 tau=%d: [Phi, Delta r] = 0 on rows %s' % (tau, {'/'.join(k): v for k, v in blocks.items()}))
# also r^HV(tau) and r^NDR separately
for N_ in (3,):
    nd = full_matrix({k: v for k, v in rmat('NDR', N_).items()})
    Cn = sp.simplify(Phi * nd - nd * Phi)
    for tau in (0, 1, 2):
        hv = full_matrix({k: v for k, v in rmat('HV', N_, tau).items() if CBLK[k[0][0]] == CBLK[k[1][0]]})
        Ch = sp.simplify(Phi * hv - hv * Phi)
        res = {}
        for grp in (('VLL',), ('VLR', 'SRL'), ('SLL', 'TLL')):
            ii = [idx_all.index((n, c)) for n in grp for c in ('O', 'Ot')]
            res['/'.join(grp)] = (all(Ch[i, j] == 0 for i in ii for j in range(len(idx_all))),
                                  all(Cn[i, j] == 0 for i in ii for j in range(len(idx_all))))
        say('   N=3 scheme parts Fierz symmetric? (HV tau=%d without flips, NDR BMU):' % tau, res)

# ------------------------------------------------------------------ 6. Delta r_5
say('\n6. Delta F = 2 basis (VLL, VLR, SLR, SLL, TLL), Ot eliminated with 4D Fierz (identical flavours):')
say('   Delta r_5 = Delta r_{O->O} + Delta r_{O->Ot} F  (Track K convention)  and the alternative')
say('   Delta r_5^alt = Delta r_{Ot->Ot} F^-1-form ... i.e. renormalizing the colour-crossed form of each operator')
B5 = ['VLL', 'VLR', 'SLR', 'SLL', 'TLL']
# identical flavours: Ot_X = sum_Y F_XY O_Y (with O_SRL == O_SLR, O_VRL == O_VLR for (sbar d)(sbar d))
alias = {'SRL': 'SLR', 'VRL': 'VLR'}


def to5(dct):
    out = {}
    for k, v in dct.items():
        k = alias.get(k, k)
        out[k] = out.get(k, 0) + v
    return out


F5 = {nm: to5(FZ[nm]) for nm in B5}
for tau in (0, 1, 2):
    vals = {}
    valsalt = {}
    for N_ in NS:
        Rd = R[(N_, tau)]
        M = {}
        Malt = {}
        for X in B5:
            row = {}
            for (a, b), v in Rd.items():
                if a != (X, 'O'):
                    continue
                Y, cY = b
                if cY == 'O':
                    for k, w in to5({Y: 1}).items():
                        row[k] = row.get(k, 0) + v * w
                else:
                    for k, w in F5.get(alias.get(Y, Y), to5(FZ[Y])).items():
                        row[k] = row.get(k, 0) + v * w
            M[X] = row
            # alternative: write the operator as its Fierzed colour-crossed form Ot' (same 4D operator):
            # O_X = sum_Z F_XZ Ot_Z ; renormalize Ot_Z, then eliminate O_W -> 4D, Ot_W -> F O
            rowa = {}
            for Z, fz in F5[X].items():
                for (a, b), v in Rd.items():
                    if a != (Z, 'Ot'):
                        continue
                    Y, cY = b
                    tgt = to5({Y: 1}) if cY == 'O' else F5.get(alias.get(Y, Y), to5(FZ[Y]))
                    for k, w in tgt.items():
                        rowa[k] = rowa.get(k, 0) + fz * v * w
            Malt[X] = rowa
        vals[N_] = M; valsalt[N_] = Malt
    Msym = [[symfit({N_: vals[N_][X].get(Y, Fr(0)) for N_ in NS}) for Y in B5] for X in B5]
    Malts = [[symfit({N_: valsalt[N_][X].get(Y, Fr(0)) for N_ in NS}) for Y in B5] for X in B5]
    say('   tau=%d Delta r_5:' % tau)
    for r in Msym:
        say('       ', [str(x) for x in r])
    if tau in TRACKK_R5:
        ok = all(sp.simplify(sp.sympify(t, locals={'N': Nsym}) - m) == 0 for rt, rm in zip(TRACKK_R5[tau], Msym) for t, m in zip(rt, rm))
        say('     vs calc/trackK:', 'AGREE' if ok else 'DISAGREE')
    say('   tau=%d Delta r_5 with each operator inserted in its Fierzed (colour-crossed) form; difference:' % tau)
    for r, r0 in zip(Malts, Msym):
        say('       ', [str(sp.factor(x - y)) for x, y in zip(r, r0)])
    say('     B_K (VLL): %s ; N=3: %s' % (sp.factor(Msym[0][0]), Msym[0][0].subs(Nsym, 3)))

open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'k2b_output.txt'), 'w').write('\n'.join(OUT) + '\n')
