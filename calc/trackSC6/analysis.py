"""SC6 analysis: second computation of the C_A S2 gauge-sector entries (E8 GG evanescent singular counterterms at
general xi, E21 GGG poles, Delta_GGG, n_3) and of their C2 S2 companions, compared entry by entry with the Track L8
numbers, which are TYPED IN here from derivation/trackL/trackL_gauge_sector.tex (Table 1, Sec. 4) and
calc/trackL8/analysis.out (nothing is imported or read from calc/trackL8 or calc/refL8).
Input: res_*.pkl from run.py (run_all.sh).  Usage: python3 -I analysis.py"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import ana
from ana import ep, xi, L, C2, CA, S2, eta, z3

NP = [0, 0]


def check(name, cond):
    NP[0 if cond else 1] += 1
    print('  [%s] %s' % ('PASS' if cond else 'FAIL', name))


def z(x):
    return sp.simplify(sp.expand(x)) == 0


def loadsum(func, classes, mode):
    out = {}
    for cls in classes:
        for k, v in ana.load(func, cls, mode).items():
            out[k] = out.get(k, 0) + v
    return out


def trunc_eta(P, orders):
    return {k: sp.expand(sum(sp.expand(v).coeff(eta, j) * eta ** j for j in range(orders.get(k, 1) + 1)))
            for k, v in P.items()}


def ser(x, n=0):
    return ana.ser(x, n)


def col(x, c):
    return ana.colour(x, c)


def P_(x):
    return ana.poles(x)


def F_(x):
    return ana.fin(x)


def show(x):
    return sp.factor(x) if x != 0 else 0


R = sp.Rational
print('=== SC6 analysis (independent generator, Taylor-in-phat kinematics, Fischer-duality hat moments)\n')

# ----------------------------------------------------------------------------------------- one loop
print('=== (a) one loop')
g1 = {m: ana.gg(loadsum('GG', ['YM1', 'F1'] if m == 'ndr' else ['F1'], m), m) for m in ('ndr', 'taylor')}
Tn1 = ser(g1['ndr']['cg'], 1); Nn1 = ser(g1['ndr']['cp'] - g1['ndr']['cg'], 1)
check('NDR one-loop GG transverse, all colours, through O(ep)', z(Nn1))
print('   NDR one loop T =', sp.collect(ser(Tn1, 0), [ep, L]))
check('NDR one-loop T pole = (3 xi CA - 13 CA + 4 S2)/(6 ep)', z(P_(Tn1) - (3 * xi * CA - 13 * CA + 4 * S2) / (6 * ep)))
# BMHV fermion bubble + BM's tree-level one-loop GG counterterm (Gs at q = p): Pi_ct = -i X_ct
#   c_gbar += S2[(2/3ep - 5/6) pbar^2 + phat^2/(3ep) + pbar^2/3],  c_bb += -S2 (2/3ep - 5/6),  pbar^2 = -1, phat^2 = -eta
cgB = ser(trunc_eta({'x': g1['taylor']['cg']}, {'x': 1})['x'], 1)
cpB = ser(trunc_eta({'x': g1['taylor']['cp']}, {'x': 1})['x'], 1)
cgB_ct = sp.expand(S2 * (-(R(2, 3) / ep - R(5, 6)) - eta / (3 * ep) - R(1, 3)))
cpB_ct = sp.expand(-S2 * (R(2, 3) / ep - R(5, 6)))
a3loop = cgB.coeff(eta, 1)
check('one-loop BMHV fermion bubble: evanescent pole only in gbar phat^2, = S2/(3ep) (a3)',
      z(P_(a3loop) - S2 / (3 * ep)) and z(P_(ser(g1['taylor']['cgh'], 0))) and z(P_(ser(g1['taylor']['chh'], 0)))
      and z(P_(ser(g1['taylor']['cbh'], 0))))
check('one-loop BMHV fermion bubble alone: N = -S2/3 (finite)', z(F_(cpB.coeff(eta, 0) - cgB.coeff(eta, 0)) + S2 / 3))
TB1 = cgB.coeff(eta, 0) + cgB_ct.coeff(eta, 0)
NB1 = cpB.coeff(eta, 0) + cpB_ct - TB1
Tn1S = col(ser(Tn1, 0), 'S2') * S2
Tn1ren = sp.expand(ser(Tn1, 0) - P_(Tn1))
check('one-loop BMHV(+BM counterterms) - NDR(MSbar): T = 5/6 S2 (z_G^(1)), N = 0',
      z(F_(TB1) - col(F_(Tn1ren), 'S2') * S2 - R(5, 6) * S2) and z(P_(TB1)) and z(F_(NB1)) and z(P_(NB1)))
check('one-loop BMHV(+ct) evanescent a3 pole cancelled', z(P_(a3loop + cgB_ct.coeff(eta, 1))))
gN1 = ana.ggg(loadsum('GGG', ['YM1', 'F1'], 'ndr'), 'ndr')
gB1 = ana.ggg(loadsum('GGG', ['F1'], 'bar'), 'bar')
gF1 = ana.ggg(loadsum('GGG', ['F1'], 'ndr'), 'ndr')
for k in ('FA', 'FB1', 'FB2', 'FC'):
    tree = 0 if k == 'FC' else 1
    d = ser(gB1[k], 0) + R(1, 6) * S2 * tree - ser(gF1[k], 0)
    check('one-loop GGG BMHV(+BM 1/6 S2) - NDR = 5/6 S2 x tree in %s (E9)' % k, z(d - R(5, 6) * S2 * tree))
check('one-loop NDR GGG pole = (9 xi CA - 17 CA + 8 S2)/(12 ep) x tree, FC pole-free',
      all(z(P_(ser(gN1[k], 0)) - (9 * xi * CA - 17 * CA + 8 * S2) / (12 * ep)) for k in ('FA', 'FB1', 'FB2'))
      and z(P_(ser(gN1['FC'], 0))))
F1N = {k: sp.expand(ser(gN1[k], 0) - P_(ser(gN1[k], 0))) for k in gN1}     # renormalized one-loop NDR GGG
print('   NDR one-loop renormalized GGG (C_A, S2):', {k: sp.collect(v, [L]) for k, v in F1N.items()})

# ----------------------------------------------------------------------------------------- GG two loops, eta^0
print('\n=== (b) GG two loops, phat = 0 part (units a^2; "two loops" = two-loop graphs + one-loop graphs with one'
      ' one-loop counterterm)')
GN = ana.gg(loadsum('GG', ['S2', 'CT1'], 'ndr'), 'ndr')
PB = loadsum('GG', ['S2', 'CT1'], 'taylor')
PB = trunc_eta(PB, {'Pgb': 1, 'Pbb': 1, 'Pgh': 1, 'Phh': 2, 'Pbh': 1, 'Phb': 1})
GB = ana.gg(PB, 'taylor')
TN = ser(GN['cg']); NN = ser(GN['cp'] - GN['cg'])
check('NDR two-loop GG transverse (N = 0) in C2S2 and CAS2, all xi, incl. poles and L', z(NN))
TB = ser(GB['cg']).coeff(eta, 0)
a2B = ser(GB['cp']).coeff(eta, 0)
NB = sp.expand(a2B - TB)
dT_ = {}
NF_ = {}
T1CA = col(F_(Tn1ren), 'CA')
for c in ('C2S2', 'CAS2'):
    tn, tb, nb = col(TN, c), col(TB, c), col(NB, c)
    print('   %s NDR T: poles %s | fin %s' % (c, show(P_(tn)), sp.collect(F_(tn), L)))
    print('   %s BMHV T: poles %s ; N: poles %s | fin %s' % (c, show(P_(tb)), show(P_(nb)), show(F_(nb))))
    comp = R(5, 6) * xi * sp.diff(T1CA, xi) if c == 'CAS2' else 0
    dT = sp.expand(F_(tb) - F_(tn) - comp)
    dT_[c] = dT; NF_[c] = F_(nb)
    check('%s Delta_T local (no L, z3)' % c, dT.free_symbols <= {xi})
    print('   %s Delta_T = %s ; N_fin = %s' % (c, show(dT), show(F_(nb))))
check('C2S2 NDR T = 1/ep - 2L + 55/6 - 8 z3', z(col(TN, 'C2S2') - (1 / ep - 2 * L + R(55, 6) - 8 * z3)))
check('C2S2 BMHV T pole = 2(2+xi)/(9ep) (E13)', z(P_(col(TB, 'C2S2')) - 2 * (2 + xi) / (9 * ep)))
check('CAS2 BMHV T poles = -(2xi+3)/(6ep^2) + (3xi^2-xi+90)/(72ep) (L8 Table 1)',
      z(P_(col(TB, 'CAS2')) - (-(2 * xi + 3) / (6 * ep ** 2) + (3 * xi ** 2 - xi + 90) / (72 * ep))))
check('CAS2 BMHV N pole = (4xi+13)/(36ep) (= 17/(36ep) KS at xi = 1)', z(P_(col(NB, 'CAS2')) - (4 * xi + 13) / (36 * ep)))
check('C2S2 BMHV N pole = 0', z(P_(col(NB, 'C2S2'))))
check('CAS2 Delta_T = (747+337xi-30xi^2)/864 (E12)', z(dT_['CAS2'] - (747 + 337 * xi - 30 * xi ** 2) / R(864)))
check('C2S2 Delta_T = (245-167xi)/432 (E12)', z(dT_['C2S2'] - (245 - 167 * xi) / R(432)))
check('CAS2 N_fin = -(73+67xi)/1080 (E10)', z(NF_['CAS2'] + (73 + 67 * xi) / R(1080)))
check('C2S2 N_fin = (17+5xi)/48 (E10)', z(NF_['C2S2'] - (17 + 5 * xi) / R(48)))

# ----------------------------------------------------------------------------------------- GG at O(phat^2)
print('\n=== (c) GG at phat != 0, O(phat^2): two-loop BMHV poles (= minus the singular counterterms)')
cg, cp = ser(GB['cg']), ser(GB['cp'])
cgh, chh, cbh, chb = ser(GB['cgh']), ser(GB['chh']), ser(GB['cbh']), ser(GB['chb'])
a = {3: cg.coeff(eta, 1), 4: cgh.coeff(eta, 0), 5: cgh.coeff(eta, 1), 6: chh.coeff(eta, 0), 7: cbh.coeff(eta, 0)}
check('pbar-phat symmetry c_{pb ph} = c_{ph pb}', z(cbh.coeff(eta, 0) - chb.coeff(eta, 0)))
for c in ('C2S2', 'CAS2'):
    check('%s non-local probe c_{pb pb} at O(phat^2) pole-free' % c, z(P_(col(cp.coeff(eta, 1), c))))
REFL8 = {('C2S2', 3): xi / (6 * ep ** 2) + (26 * xi - 43) / (72 * ep),
         ('CAS2', 3): -(31 * xi + 95) / (144 * ep ** 2) + (360 * xi ** 2 - 3787 * xi + 4717) / (8640 * ep),
         ('CAS2', 4): -(4 * xi ** 2 - 9 * xi + 109) / (144 * ep ** 2) + (620 * xi ** 2 + 549 * xi + 15311) / (8640 * ep),
         ('CAS2', 5): -(xi ** 2 - 2 * xi - 10) / (36 * ep ** 2) + (155 * xi ** 2 + 218 * xi - 1958) / (2160 * ep),
         ('CAS2', 6): -(xi - 5) * (xi + 2) / (36 * ep ** 2) + (155 * xi ** 2 + 159 * xi - 1874) / (2160 * ep),
         ('CAS2', 7): -(xi ** 2 + 44) / (72 * ep ** 2) + (49 * xi ** 2 - 99 * xi + 1163) / (864 * ep)}
NAMES = {3: 'Gbar boxhat Gbar (gbar phat^2)', 4: 'Ghat boxbar Ghat (ghat pbar^2)', 5: 'Ghat boxhat Ghat (ghat phat^2)',
         6: 'Ghat dhat dhat Ghat (phat phat)', 7: 'Gbar dbar dhat Ghat (pbar phat + phat pbar)'}
for c in ('C2S2', 'CAS2'):
    for j in (3, 4, 5, 6, 7):
        v = col(a[j], c)
        pv = P_(v)
        print('   %s a%d [%s]: poles %s' % (c, j, NAMES[j], show(pv)))
        check('%s a%d poles local (no L)' % (c, j), L not in pv.free_symbols)
        ref = REFL8.get((c, j), 0)
        check('%s a%d poles = L8 (trackL_gauge_sector Table 1%s)' % (c, j, '' if ref else ': zero'), z(pv - ref))
# finite parts: L8 expands at fixed p^2, this code at fixed pbar^2: a3^L8 = a3 - d a1/dL, a5^L8 = a5 - d a4/dL,
# a6, a7 unchanged (no lower-order partner).  L8 finite parts typed in from calc/trackL8/analysis.out section (c).
FL8 = {('C2S2', 3): -L ** 2 * xi / 6 - L * (12 * xi - 13) / 36 - (57024 * xi * z3 - 81188 * xi - 8640 * z3 + 17635) / R(30240),
       ('CAS2', 3): L ** 2 * (31 * xi + 95) / 144 - L * (140 * xi ** 3 + 380 * xi ** 2 + 6413 * xi + 13077) / 4320
       - (-313600 * xi ** 3 + 1036800 * xi ** 2 * z3 - 2131600 * xi ** 2 - 3732480 * xi * z3 - 3015891 * xi - 207360 * z3 - 10479379) / R(3628800),
       ('CAS2', 4): L ** 2 * (4 * xi ** 2 - 9 * xi + 109) / 144 - L * (100 * xi ** 3 + 400 * xi ** 2 - 1391 * xi + 18891) / 4320
       + (32000 * xi ** 3 + 39100 * xi ** 2 - 362731 * xi + 3704831) / R(518400),
       ('CAS2', 5): L ** 2 * (xi ** 2 - 2 * xi - 10) / 36 - L * (50 * xi ** 3 + 215 * xi ** 2 - 457 * xi - 2583) / 1080
       + (16000 * xi ** 3 + 48975 * xi ** 2 - 128412 * xi - 751688) / R(129600),
       ('CAS2', 6): L ** 2 * (xi - 5) * (xi + 2) / 36 - L * (70 * xi ** 3 + 105 * xi ** 2 - 1341 * xi - 2014) / 1080
       + (22400 * xi ** 3 + 18575 * xi ** 2 - 457461 * xi - 472114) / R(129600),
       ('CAS2', 7): L ** 2 * (xi ** 2 + 44) / 72 - L * (10 * xi ** 3 + 29 * xi ** 2 - xi + 1465) / 432
       - (-22400 * xi ** 3 + 41472 * xi ** 2 * z3 - 73049 * xi ** 2 - 77760 * xi * z3 + 90395 * xi + 36288 * z3 - 1900801) / R(362880)}
a1full = cg.coeff(eta, 0)
partner = {3: a1full, 4: 0, 5: a[4], 6: 0, 7: 0}
for (c, j), ref in FL8.items():
    mine = F_(sp.expand(col(a[j], c) - sp.diff(col(partner[j], c), L) if partner[j] != 0 else col(a[j], c)))
    check('%s a%d finite part (converted to fixed-p^2 expansion) = L8 analysis.out' % (c, j), z(mine - ref))
# KS 2504.06080 (4.2) at xi = 1 in KS units (C_A S2 rows: 2 Y = (a1, -a2, a3, a4, a5, -a6, -2 a7) for sum S2, C_A = 2)
KS = {3: -R(7, 8) / ep ** 2 + R(43, 288) / ep, 4: -R(13, 18) / ep ** 2 + R(103, 54) / ep,
      5: R(11, 36) / ep ** 2 - R(317, 432) / ep, 6: -R(1, 3) / ep ** 2 + R(13, 18) / ep, 7: R(5, 4) / ep ** 2 - R(371, 144) / ep}
SGN = {3: 1, 4: 1, 5: 1, 6: -1, 7: -2}
for j in (3, 4, 5, 6, 7):
    v = P_(col(a[j], 'CAS2')).subs(xi, 1)
    check('CAS2 a%d at xi = 1 = KS (4.2) %s (KS sum-S2 units: %s x a)' % (j, KS[j], SGN[j]), z(SGN[j] * v - KS[j]))
check('C2S2 a3 at xi = 1 = KS 1/(12ep^2) - 17/(144ep)', z(P_(col(a[3], 'C2S2')).subs(xi, 1) / 2 - (R(1, 12) / ep ** 2 - R(17, 144) / ep)))

# ----------------------------------------------------------------------------------------- GGG
print('\n=== (d) GGG at (p,-p,0), phat = 0')
GGN = ana.ggg(loadsum('GGG', ['S2', 'CT1'], 'ndr'), 'ndr')
GGB = ana.ggg(loadsum('GGG', ['S2', 'CT1'], 'bar'), 'bar')
D = {}
for c in ('C2S2', 'CAS2'):
    for k in ('FA', 'FB1', 'FB2', 'FC'):
        fn, fb = col(ser(GGN[k]), c), col(ser(GGB[k]), c)
        comp = R(5, 6) * xi * sp.diff(col(F1N[k], 'CA'), xi) if c == 'CAS2' else 0
        D[(c, k)] = sp.expand(F_(fb) - F_(fn) - comp)
        print('   %s %s: NDR poles %s | BMHV poles %s | Delta %s' % (c, k, show(P_(fn)), show(P_(fb)), show(D[(c, k)])))
        D[(c, k, 'PN')] = P_(fn); D[(c, k, 'PB')] = P_(fb); D[(c, k, 'fn')] = fn; D[(c, k, 'fb')] = fb
    check('%s GGG BMHV and NDR poles local and of tree form (FA = FB1 = FB2, FC pole-free)' % c,
          all(z(D[(c, 'FA', s)] - D[(c, kk, s)]) for s in ('PN', 'PB') for kk in ('FB1', 'FB2'))
          and z(D[(c, 'FC', 'PN')]) and z(D[(c, 'FC', 'PB')]) and L not in D[(c, 'FA', 'PB')].free_symbols
          and L not in D[(c, 'FA', 'PN')].free_symbols)
    check('%s Delta_GGG local (no L, z3) and of tree form (FA = FB1 = FB2, FC = 0)' % c,
          D[(c, 'FA')].free_symbols <= {xi} and z(D[(c, 'FA')] - D[(c, 'FB1')]) and z(D[(c, 'FA')] - D[(c, 'FB2')])
          and z(D[(c, 'FC')]))
check('C2S2 GGG BMHV pole = (xi+1)/(6ep) (L8)', z(D[('C2S2', 'FA', 'PB')] - (xi + 1) / (6 * ep)))
check('C2S2 GGG NDR pole = 1/ep', z(D[('C2S2', 'FA', 'PN')] - 1 / ep))
check('CAS2 GGG BMHV poles = -(2xi+3)/(4ep^2) + (18xi^2-87xi+136)/(288ep) (E21)',
      z(D[('CAS2', 'FA', 'PB')] - (-(2 * xi + 3) / (4 * ep ** 2) + (18 * xi ** 2 - 87 * xi + 136) / (288 * ep))))
check('CAS2 GGG NDR poles = -(2xi+3)/(4ep^2) + 25/(24ep) (L8)',
      z(D[('CAS2', 'FA', 'PN')] - (-(2 * xi + 3) / (4 * ep ** 2) + R(25, 24) / ep)))
check('xi = 1: C2S2 BMHV GGG pole 1/(3ep) and CAS2 -5/(4ep^2) + 67/(288ep) (KS/L)',
      z(D[('C2S2', 'FA', 'PB')].subs(xi, 1) - 1 / (3 * ep)) and
      z(D[('CAS2', 'FA', 'PB')].subs(xi, 1) - (-R(5, 4) / ep ** 2 + R(67, 288) / ep)))
check('C2S2 Delta_GGG = (99-53xi)/144 (L8, refL8)', z(D[('C2S2', 'FA')] - (99 - 53 * xi) / R(144)))
check('CAS2 Delta_GGG = (673+9282xi-900xi^2)/17280 (E21)', z(D[('CAS2', 'FA')] - (673 + 9282 * xi - 900 * xi ** 2) / R(17280)))

print('\n=== (e) finite GGG counterterm n_3 = (z_g + z_G/2) + z_G - Delta_GGG')
zgG = {'C2S2': 0, 'CAS2': -(60 * xi ** 2 - 243 * xi + 1775) / R(3456)}        # E12 input (two-code, not recomputed)
n3l, n3k = {}, {}
for c in ('C2S2', 'CAS2'):
    n3l[c] = sp.expand(zgG[c] + dT_[c] - D[(c, 'FA')])
    n3k[c] = sp.expand(n3l[c] + NF_[c])
    print('   %s: n3_long = %s   n3_KS = %s   [xi = 1: %s, %s]' % (c, show(n3l[c]), show(n3k[c]), n3l[c].subs(xi, 1),
                                                                     n3k[c].subs(xi, 1)))
check('C2S2 n3_long = -(2xi+13)/108', z(n3l['C2S2'] + (2 * xi + 13) / R(108)))
check('C2S2 n3_KS = (37xi+101)/432', z(n3k['C2S2'] - (37 * xi + 101) / R(432)))
check('CAS2 n3_long = (5392-1327xi)/17280 (E21)', z(n3l['CAS2'] - (5392 - 1327 * xi) / R(17280)))
check('CAS2 n3_KS = (4224-2399xi)/17280 (E21)', z(n3k['CAS2'] - (4224 - 2399 * xi) / R(17280)))
check('xi = 1: n3_KS = 23/72 C2S2 + 365/3456 CAS2 (KS (4.19))',
      n3k['C2S2'].subs(xi, 1) == R(23, 72) and n3k['CAS2'].subs(xi, 1) == R(365, 3456))
# observation only, not a check: no identity requires n3 to be linear in xi (referee SC6, verdict 5)
print('   observation (not a check): n3_long degree in xi = %s' % {c: sp.degree(n3l[c], xi) for c in n3l})
print('   NOTE: n3[CAS2] at xi != 1 is a determination from E12 z_g + z_G/2, Delta_T, Delta_GGG; no identity tests it')

print('\n=== (f) direct Slavnov-Taylor test in C2S2 (linear identity, no E12 input, no conversion formula)')
TT = {'N': TN, 'B': TB}
NNs = {'N': NN, 'B': NB}
for s, GG3 in (('N', GGN), ('B', GGB)):
    t = col(TT[s], 'C2S2'); n = col(NNs[s], 'C2S2')
    fa, fb1, fb2, fc = [col(ser(GG3[k]), 'C2S2') for k in ('FA', 'FB1', 'FB2', 'FC')]
    r1 = sp.expand(t - fb2); r2 = sp.expand(t + n - (2 * fa - fb1 + fc))
    if s == 'N':
        check('NDR C2S2: F_B2 = T and 2F_A - F_B1 + F_C = T + N exactly (poles, L, z3, all xi)', z(r1) and z(r2))
    else:
        print('   BMHV: [T - F_B2]_fin = %s ; [T + N - (2F_A - F_B1 + F_C)]_fin = %s' % (show(F_(r1)), show(F_(r2))))
        check('BMHV C2S2: [T - F_B2]_fin = n3_long[C2S2] and the second = n3_KS[C2S2]',
              z(F_(r1) - n3l['C2S2']) and z(F_(r2) - n3k['C2S2']))
print('\nPASS %d  FAIL %d' % tuple(NP))
