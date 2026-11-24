"""SC6 analysis: second code for the C_A S2 gauge-sector entries (E8 GG evanescent poles at general xi, E21 GGG
poles, Delta_GGG and n_3), compared entry by entry with calc/trackL8 (numbers typed in from
derivation/trackL/trackL_gauge_sector.tex and calc/trackL8/analysis.out, not imported).
Usage: python3 -I analysis.py   (needs res_*.pkl from run_all.sh)"""
import os, sys, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import decomp as D

HERE = os.path.dirname(os.path.abspath(__file__))
ep, xi, L, z3 = D.ep, D.xi, D.L, D.z3
NPASS = [0, 0]


def check(name, cond):
    NPASS[0 if cond else 1] += 1
    print('  [%s] %s' % ('PASS' if cond else 'FAIL', name))


def load(job):
    return pickle.load(open(os.path.join(HERE, 'res_%s.pkl' % job), 'rb'))


def total(job, L2=True):
    r = load(job)
    if 'two' in r:
        return {k: D.withL(r['two'][k], 2) + D.withL(r['one'][k], 1) for k in r['two']}
    return {k: D.withL(v, 1) for k, v in r['one'].items()}


def cs(e):
    return D.colour_split(e)


def poles(e):
    e = D.ser(e, -2, 0)
    return sp.expand(e.coeff(ep, -2) * ep ** -2 + e.coeff(ep, -1) * ep ** -1)


def fin(e, Lval=None):
    e = D.ser(e, -2, 0).coeff(ep, 0)
    return sp.expand(e if Lval is None else e.subs(L, Lval))


def same(a, b):
    return sp.simplify(sp.expand(a - b)) == 0


def pr(e):
    return sp.factor(e) if e != 0 else 0


def show_poles(e):
    e = D.ser(e, -2, 0)
    p2, p1 = sp.factor(e.coeff(ep, -2)), sp.factor(e.coeff(ep, -1))
    return '(%s)/ep^2 + (%s)/ep' % (p2, p1)


def main():
    print('=== SC6 analysis: second code for C_A S2 GG evanescent poles (E8) and GGG (E21) at general xi\n')
    print('=== (a) one loop')
    g1n = {k: D.gg(total(j), 4 - 2 * ep if j.endswith('N') else 4) for k, j in (('N', 'GG1N'),)}['N']
    g1b = D.gg(total('GG1Bh'), 4)
    TN = cs(g1n['T'])
    check('NDR GG one loop transverse (N = 0, all colours)', all(v == 0 for v in cs(g1n['N']).values()))
    check('NDR GG one loop S2: 2/3 (1/ep - L) + 10/9', same(D.ser(TN['S2'], -1, 0), sp.Rational(2, 3) / ep - sp.Rational(2, 3) * L + sp.Rational(10, 9)))
    tca = sp.expand((3 * xi - 13) / 6 * (1 / ep - L) - (9 * xi ** 2 + 18 * xi + 97) / 36)
    check('NDR GG one loop C_A: (3xi-13)/6 (1/ep - L) - (9xi^2+18xi+97)/36', same(D.ser(TN['CA'], -1, 0), tca))
    TB = cs(g1b['T'])
    dT = sp.expand(D.ser(TB['S2'] - TN['S2'], -1, 0))
    check('one-loop S2 BMHV - NDR: T = 1/3, N = -1/3 (fermion bubble alone)',
          same(dT, sp.Rational(1, 3)) and same(D.ser(cs(g1b['N'])['S2'], -1, 0), -sp.Rational(1, 3)))
    a3b = D.ser(cs(g1b['a3'])['S2'], -1, 0)
    check('one-loop S2 evanescent pole: a3 = 1/(3ep) (gbar phat^2), no hatted-index S2 part',
          same(poles(a3b), 1 / (3 * ep)) and all(cs(g1b[k])['S2'] == 0 for k in ('a4', 'a5', 'a6', 'a7')))
    # BM's GG counterterm as a tree contribution: Pi_ct = (2/(3ep)-5/6)(gbar pbar^2 - pbar pbar) + 1/(3ep) gbar phat^2 + 1/3 gbar pbar^2
    a1ct = -(sp.Rational(2, 3) / ep - sp.Rational(5, 6)) - sp.Rational(1, 3)
    a2ct = -(sp.Rational(2, 3) / ep - sp.Rational(5, 6))
    a3ct = -1 / (3 * ep)
    T_ren = D.ser(TB['S2'] + a1ct, -1, 0)
    N_ren = D.ser(cs(g1b['N'])['S2'] + a2ct - a1ct, -1, 0)
    check('BM one-loop GG counterterm (singular part) removes every S2 pole (T, N, a3)',
          poles(T_ren) == 0 and poles(N_ren) == 0 and poles(a3b + a3ct) == 0)
    check('BMHV + BM finite GG term - NDR: T = 5/6 S2 (z_G), N = 0', same(sp.expand(T_ren - D.ser(TN['S2'], -1, 0)), sp.Rational(5, 6)) and N_ren == 0)
    yms = ['a3', 'a4', 'a5', 'a6', 'a7']
    cov = all(same(D.ser(cs(g1b[k])['CA'], -1, 0), D.ser(cs(g1b['T'])['CA'] + (cs(g1b['T'])['CA'].diff(L) if k in ('a3', 'a5') else 0), -1, 0)) for k in yms)
    check('one-loop pure YM in BMHV at phat != 0 is O(d) covariant: a4 = a6 = a7 = a1, a3 = a5 = a1 + dT/dL (scale pbar^2)', cov)
    f1n = D.ggg(total('GGG1N'), 4 - 2 * ep)
    f1b = D.ggg(total('GGG1B'), 4)
    ok = True
    okp = True
    for k in ('FA', 'FB1', 'FB2'):
        dd = D.ser(cs(f1b[k])['S2'] - cs(f1n[k])['S2'], -1, 0)
        ok &= same(dd, sp.Rational(2, 3))
        okp &= same(poles(cs(f1b[k])['S2']), sp.Rational(2, 3) / ep)
    ok &= same(D.ser(cs(f1b['FC'])['S2'] - cs(f1n['FC'])['S2'], -1, 0), 0)
    check('one-loop GGG S2: BMHV pole = 2/(3ep) x tree (BM singular -2/(3ep) S2 Sbar_GGG)', okp)
    check('one-loop GGG S2: BMHV - NDR = 2/3 x tree, F_C equal (so BM finite 1/6 gives z_g + 3/2 z_G = 5/6)', ok)
    caF = {k: cs(f1n[k])['CA'] for k in f1n}
    check('NDR GGG one loop C_A pole (9xi-17)/12 in FA, FB1, FB2; FC finite',
          all(same(poles(caF[k]), (9 * xi - 17) / (12 * ep)) for k in ('FA', 'FB1', 'FB2')) and poles(caF['FC']) == 0)
    check('NDR GGG one loop: FA, FB, FC finite parts = trackL8 (-(27xi^2+54xi+11)/72, -(9xi^2+61)/36, (3xi^2+18xi-37)/12)',
          same(fin(caF['FA'], 0), -(27 * xi ** 2 + 54 * xi + 11) / 72) and same(fin(caF['FB1'], 0), -(9 * xi ** 2 + 61) / 36)
          and same(fin(caF['FC'], 0), (3 * xi ** 2 + 18 * xi - 37) / 12) and same(caF['FB1'], caF['FB2']))

    print('\n=== (b) GG two loops at phat = 0: T, N, Delta_T, N_fin')
    g2n = D.gg(total('GG2N'), 4 - 2 * ep)
    g2b = D.gg(total('GG2Bh'), 4)
    res = {}
    for col in ('C2S2', 'CAS2'):
        TNc, TBc = cs(g2n['T'])[col], cs(g2b['T'])[col]
        NNc, NBc = cs(g2n['N'])[col], cs(g2b['N'])[col]
        print('  %s NDR T: poles %s | fin(L=0) %s' % (col, show_poles(TNc), pr(fin(TNc, 0))))
        print('  %s BMHV T: poles %s | BMHV N: poles %s, fin %s' % (col, show_poles(TBc), show_poles(NBc), pr(fin(NBc, 0))))
        comp = 0
        if col == 'CAS2':
            comp = sp.Rational(5, 6) * xi * sp.diff(fin(TN['CA'], 0), xi)
        dT = sp.expand(fin(TBc, 0) - fin(TNc, 0) - comp)
        dTL = sp.expand(fin(TBc) - fin(TNc) - (sp.Rational(5, 6) * xi * sp.diff(fin(TN['CA']), xi) if col == 'CAS2' else 0))
        res[col] = dict(dT=dT, Nfin=fin(NBc, 0))
        print('  %s Delta_T = %s ; N_fin = %s' % (col, pr(dT), pr(fin(NBc, 0))))
        check('%s NDR transverse at two loops (N = 0 incl. poles and L)' % col, sp.expand(NNc) == 0)
        check('%s Delta_T local (no L, z3)' % col, not dTL.has(L) and not dT.has(z3))
        check('%s BMHV poles local (no L in poles of T, N)' % col, not poles(TBc).has(L) and not poles(NBc).has(L))
    check('C2S2 NDR T = 1/ep - 2L + 55/6 - 8z3 (trackL8)', same(D.ser(cs(g2n['T'])['C2S2'], -2, 0), 1 / ep - 2 * L + sp.Rational(55, 6) - 8 * z3))
    tca_w = (5 / (4 * ep) - (2 * xi + 3) / (6 * ep ** 2) + L ** 2 * (2 * xi + 3) / 6 + L * (6 * xi ** 2 - 4 * xi - 75) / 18
             + (-40 * xi ** 2 - 40 * xi + 288 * z3 + 531) / 72)
    check('CAS2 NDR T full function = trackL8 (poles, L^2, L, z3, all xi)', same(D.ser(cs(g2n['T'])['CAS2'], -2, 0), tca_w))
    check('CAS2 BMHV T poles = trackL8 -(2xi+3)/(6ep^2) + (3xi^2-xi+90)/(72ep)',
          same(poles(cs(g2b['T'])['CAS2']), -(2 * xi + 3) / (6 * ep ** 2) + (3 * xi ** 2 - xi + 90) / (72 * ep)))
    check('CAS2 BMHV N pole = (4xi+13)/(36ep) (trackL8; KS 17/(36ep) at xi=1)', same(poles(cs(g2b['N'])['CAS2']), (4 * xi + 13) / (36 * ep)))
    check('C2S2 BMHV T pole = 2(2+xi)/(9ep), N pole 0 (E13, refL8)', same(poles(cs(g2b['T'])['C2S2']), 2 * (2 + xi) / (9 * ep)) and poles(cs(g2b['N'])['C2S2']) == 0)
    check('CAS2 Delta_T = (747+337xi-30xi^2)/864 (E12)', same(res['CAS2']['dT'], (747 + 337 * xi - 30 * xi ** 2) / 864))
    check('CAS2 N_fin = -(73+67xi)/1080 (E10)', same(res['CAS2']['Nfin'], -(73 + 67 * xi) / 1080))
    check('C2S2 Delta_T = (245-167xi)/432 (E12)', same(res['C2S2']['dT'], (245 - 167 * xi) / 432))
    check('C2S2 N_fin = (17+5xi)/48 (E10)', same(res['C2S2']['Nfin'], (17 + 5 * xi) / 48))

    print('\n=== (c) GG at phat != 0: two-loop BMHV evanescent poles (= -singular counterterms)')
    worker = {('C2S2', 'a3'): xi / (6 * ep ** 2) + (26 * xi - 43) / (72 * ep),
              ('CAS2', 'a3'): -(31 * xi + 95) / (144 * ep ** 2) + (360 * xi ** 2 - 3787 * xi + 4717) / (8640 * ep),
              ('CAS2', 'a4'): -(4 * xi ** 2 - 9 * xi + 109) / (144 * ep ** 2) + (620 * xi ** 2 + 549 * xi + 15311) / (8640 * ep),
              ('CAS2', 'a5'): -(xi ** 2 - 2 * xi - 10) / (36 * ep ** 2) + (155 * xi ** 2 + 218 * xi - 1958) / (2160 * ep),
              ('CAS2', 'a6'): -(xi - 5) * (xi + 2) / (36 * ep ** 2) + (155 * xi ** 2 + 159 * xi - 1874) / (2160 * ep),
              ('CAS2', 'a7'): -(xi ** 2 + 44) / (72 * ep ** 2) + (49 * xi ** 2 - 99 * xi + 1163) / (864 * ep)}
    for k in ('C2S2', 'CAS2'):
        for a in ('a4', 'a5', 'a6', 'a7'):
            worker.setdefault((k, a), 0)
    # KS 2504.06080 (4.2) at xi = 1, C_AS2 entries in KS normalisation (C_A = 2): a3, a4, a5, -a6, -2 a7
    ks = {'a3': (-sp.Rational(7, 8), sp.Rational(43, 288)), 'a4': (-sp.Rational(13, 18), sp.Rational(103, 54)),
          'a5': (sp.Rational(11, 36), -sp.Rational(317, 432)), 'a6': (-sp.Rational(1, 3), sp.Rational(13, 18)),
          'a7': (sp.Rational(5, 4), -sp.Rational(371, 144))}
    ksfac = {'a3': 1, 'a4': 1, 'a5': 1, 'a6': -1, 'a7': -2}
    for col in ('C2S2', 'CAS2'):
        for a in ('a3', 'a4', 'a5', 'a6', 'a7'):
            v = cs(g2b[a])[col]
            p = poles(v)
            print('  %s %s: poles %s' % (col, a, show_poles(v)))
            check('%s %s poles local (no L)' % (col, a), not p.has(L))
            check('%s %s poles = trackL8 (general xi)' % (col, a), same(p, worker[(col, a)]))
            if col == 'CAS2':
                p1 = sp.expand(p.subs(xi, 1) * ksfac[a])
                check('CAS2 %s at xi=1 = KS (4.2) (%s/ep^2 + %s/ep)' % (a, ks[a][0], ks[a][1]),
                      same(p1, ks[a][0] / ep ** 2 + ks[a][1] / ep))
    for col in ('C2S2', 'CAS2'):
        check('%s a7 = a7 transposed (pbar phat + phat pbar symmetry, full function)' % col,
              same(D.ser(cs(g2b['a7'])[col], -2, 0), D.ser(cs(g2b['a7t'])[col], -2, 0)))
        check('%s non-local O(phat^2) probe in the pbar pbar structure pole-free' % col, poles(cs(g2b['nl_bb'])[col]) == 0)
        check('%s no other O(phat^2) hat-hat or hat-bar structure' % col,
              all(sp.expand(cs(g2b[k])[col]) == 0 for k in ('hh_rest', 'hb_rest')))
    # finite parts of a3 (scale pbar^2 here; trackL8 uses p^2: a3_here = a3_L8 + d a1/dL at L = 0)
    a3w_C2 = -(57024 * xi * z3 - 81188 * xi - 8640 * z3 + 17635) / 30240
    a3_here = fin(cs(g2b['a3'])['C2S2'], 0)
    da1 = sp.diff(fin(cs(g2b['T'])['C2S2']), L).subs(L, 0)
    check('C2S2 a3 finite part = trackL8/refL8 after the scale change p^2 -> pbar^2', same(a3_here, a3w_C2 + da1))
    a3w_CA = -(-313600 * xi ** 3 + 1036800 * xi ** 2 * z3 - 2131600 * xi ** 2 - 3732480 * xi * z3 - 3015891 * xi - 207360 * z3 - 10479379) / 3628800
    a3_CA = fin(cs(g2b['a3'])['CAS2'], 0)
    da1c = sp.diff(fin(cs(g2b['T'])['CAS2']), L).subs(L, 0)
    check('CAS2 a3 finite part = trackL8 after the scale change', same(a3_CA, a3w_CA + da1c))
    fw = {'a4': (32000 * xi ** 3 + 39100 * xi ** 2 - 362731 * xi + 3704831) / 518400,
          'a5': (16000 * xi ** 3 + 48975 * xi ** 2 - 128412 * xi - 751688) / 129600,
          'a6': (22400 * xi ** 3 + 18575 * xi ** 2 - 457461 * xi - 472114) / 129600,
          'a7': -(-22400 * xi ** 3 + 41472 * xi ** 2 * z3 - 73049 * xi ** 2 - 77760 * xi * z3 + 90395 * xi + 36288 * z3 - 1900801) / 362880}
    for a, w in fw.items():
        here = fin(cs(g2b[a])['CAS2'], 0)
        shift = sp.diff(fin(cs(g2b['T'])['CAS2']), L).subs(L, 0) if a == 'a5' else 0
        print('  CAS2 %s finite (L=0, scale pbar^2): %s ; minus trackL8 (scale p^2): %s' % (a, pr(here), pr(sp.expand(here - w))))

    print('\n=== (d) GGG at (p,-p,0), phat = 0')
    f2n = D.ggg(total('GGG2N'), 4 - 2 * ep)
    f2b = D.ggg(total('GGG2B'), 4)
    out = {}
    for col in ('C2S2', 'CAS2'):
        dl = {}
        for k in ('FA', 'FB1', 'FB2', 'FC'):
            bn, bb = cs(f2n[k])[col], cs(f2b[k])[col]
            comp = sp.Rational(5, 6) * xi * sp.diff(fin(caF[k], 0), xi) if col == 'CAS2' else 0
            compL = sp.Rational(5, 6) * xi * sp.diff(fin(caF[k]), xi) if col == 'CAS2' else 0
            dl[k] = sp.expand(fin(bb, 0) - fin(bn, 0) - comp)
            dL = sp.expand(fin(bb) - fin(bn) - compL)
            print('  %s %s: NDR poles %s | BMHV poles %s | Delta %s' % (col, k, show_poles(bn), show_poles(bb), pr(dl[k])))
            check('%s %s Delta local (no L, z3)' % (col, k), not dL.has(L) and not dL.has(z3))
        check('%s Delta: FA = FB1 = FB2, FC = 0 (single tree structure)' % col,
              same(dl['FA'], dl['FB1']) and same(dl['FA'], dl['FB2']) and dl['FC'] == 0)
        pb = [poles(cs(f2b[k])[col]) for k in ('FA', 'FB1', 'FB2', 'FC')]
        check('%s BMHV GGG poles of tree form, local' % col, same(pb[0], pb[1]) and same(pb[0], pb[2]) and pb[3] == 0 and not pb[0].has(L))
        pn = [poles(cs(f2n[k])[col]) for k in ('FA', 'FB1', 'FB2', 'FC')]
        check('%s NDR GGG poles of tree form, local' % col, same(pn[0], pn[1]) and same(pn[0], pn[2]) and pn[3] == 0 and not pn[0].has(L))
        out[col] = dict(D=dl['FA'], pB=pb[0], pN=pn[0])
    check('C2S2 BMHV GGG pole = (xi+1)/(6ep) (trackL8, refL8)', same(out['C2S2']['pB'], (xi + 1) / (6 * ep)))
    check('CAS2 BMHV GGG poles = -(2xi+3)/(4ep^2) + (18xi^2-87xi+136)/(288ep) (trackL8)',
          same(out['CAS2']['pB'], -(2 * xi + 3) / (4 * ep ** 2) + (18 * xi ** 2 - 87 * xi + 136) / (288 * ep)))
    check('CAS2 BMHV GGG poles at xi=1 = KS (4.10): -5/(4ep^2) + 67/(288ep)', same(out['CAS2']['pB'].subs(xi, 1), -sp.Rational(5, 4) / ep ** 2 + sp.Rational(67, 288) / ep))
    check('C2S2 NDR GGG pole 1/ep ; CAS2 NDR -(2xi+3)/(4ep^2) + 25/(24ep) (trackL8)',
          same(out['C2S2']['pN'], 1 / ep) and same(out['CAS2']['pN'], -(2 * xi + 3) / (4 * ep ** 2) + sp.Rational(25, 24) / ep))
    check('C2S2 Delta_GGG = (99-53xi)/144 (trackL8, refL8)', same(out['C2S2']['D'], (99 - 53 * xi) / 144))
    check('CAS2 Delta_GGG = (673+9282xi-900xi^2)/17280 (trackL8, E21)', same(out['CAS2']['D'], (673 + 9282 * xi - 900 * xi ** 2) / 17280))

    print('\n=== (e) NDR coupling renormalisation from this code alone: Z_g = Z_1 Z_3^(-3/2), S2 colours')
    # one-loop Z's (Lagrangian coefficients = minus the poles of the ratio-to-tree functions)
    d3 = {c: -poles(v) for c, v in TN.items()}
    d1 = {c: -poles(v) for c, v in cs(f1n['FA']).items()}
    d3_2 = {c: -poles(cs(g2n['T'])[c]) for c in ('C2S2', 'CAS2')}
    d1_2 = {c: -poles(cs(f2n['FA'])[c]) for c in ('C2S2', 'CAS2')}
    zg = {}
    zg['C2S2'] = sp.expand(d1_2['C2S2'] - sp.Rational(3, 2) * d3_2['C2S2'])
    cross = (-sp.Rational(3, 2) * (d1['CA'] * d3['S2'] + d1['S2'] * d3['CA']) + sp.Rational(15, 8) * 2 * d3['CA'] * d3['S2'])
    zg['CAS2'] = sp.expand(d1_2['CAS2'] - sp.Rational(3, 2) * d3_2['CAS2'] + cross)
    print('  Z_g^(2): C2S2 %s ; CAS2 %s' % (show_poles(zg['C2S2']), show_poles(zg['CAS2'])))
    # beta0 = 11/3 CA - 2/3 S2, beta1 = 34/3 CA^2 - 10/3 CA S2 - 2 C2 S2 (Weyl): Z_g^(2) = 3 beta0^2/(8 ep^2) - beta1/(4 ep)
    check('Z_g^(2) xi-independent and = 3beta0^2/(8ep^2) - beta1/(4ep) in C2S2 (1/(2ep)) and CAS2 (-11/(6ep^2) + 5/(6ep))',
          same(zg['C2S2'], 1 / (2 * ep)) and same(zg['CAS2'], -sp.Rational(11, 6) / ep ** 2 + sp.Rational(5, 6) / ep))

    print('\n=== (f) finite GGG counterterm n_3 (Lagrangian a^2 n_3 x barred tree cubic term)')
    zg_half = {'C2S2': 0, 'CAS2': -(60 * xi ** 2 - 243 * xi + 1775) / 3456}     # E12 (two-code input, not recomputed)
    n3 = {}
    for col in ('C2S2', 'CAS2'):
        nl = sp.expand(zg_half[col] + res[col]['dT'] - out[col]['D'])
        nks = sp.expand(nl + res[col]['Nfin'])
        n3[col] = (nl, nks)
        print('  %s: n3^long = %s ; n3^KS = %s   [xi=1: %s, %s]' % (col, pr(nl), pr(nks), nl.subs(xi, 1), nks.subs(xi, 1)))
    check('C2S2 n3^long = -(2xi+13)/108, n3^KS = (37xi+101)/432 (trackL8, refL8)',
          same(n3['C2S2'][0], -(2 * xi + 13) / 108) and same(n3['C2S2'][1], (37 * xi + 101) / 432))
    check('CAS2 n3^long = (5392-1327xi)/17280 (trackL8, E21)', same(n3['CAS2'][0], (5392 - 1327 * xi) / 17280))
    check('CAS2 n3^KS = (4224-2399xi)/17280 (trackL8, E21)', same(n3['CAS2'][1], (4224 - 2399 * xi) / 17280))
    check('KS (4.19) at xi = 1: n3^KS = 23/72 C2S2 + 365/3456 CAS2',
          same(n3['C2S2'][1].subs(xi, 1), sp.Rational(23, 72)) and same(n3['CAS2'][1].subs(xi, 1), sp.Rational(365, 3456)))
    check('n3 linear in xi (xi^2 cancels between Delta_GGG and the GG/ghost input)', sp.degree(n3['CAS2'][0], xi) <= 1)

    print('\n=== (g) direct Slavnov-Taylor test in C2S2 (no ghost input, no conversion formula)')
    T2n, N2n = cs(g2n['T'])['C2S2'], cs(g2n['N'])['C2S2']
    T2b, N2b = cs(g2b['T'])['C2S2'], cs(g2b['N'])['C2S2']
    Fn = {k: cs(f2n[k])['C2S2'] for k in f2n}
    Fb = {k: cs(f2b[k])['C2S2'] for k in f2b}
    check('NDR C2S2: F_B2 = T and 2F_A - F_B1 + F_C = T + N exactly',
          same(D.ser(Fn['FB2'] - T2n, -2, 0), 0) and same(D.ser(2 * Fn['FA'] - Fn['FB1'] + Fn['FC'] - T2n - N2n, -2, 0), 0))
    r1 = fin(T2b - Fb['FB2'], 0)
    r2 = fin(T2b + N2b - (2 * Fb['FA'] - Fb['FB1'] + Fb['FC']), 0)
    check('BMHV C2S2: [T - F_B2]_fin = n3^long and [T + N - (2F_A - F_B1 + F_C)]_fin = n3^KS',
          same(r1, n3['C2S2'][0]) and same(r2, n3['C2S2'][1]))

    print('\n%d checks, %d pass, %d FAIL' % (NPASS[0] + NPASS[1], NPASS[0], NPASS[1]))
    pickle.dump(dict(n3=n3, ggg=out, gg=res), open(os.path.join(HERE, 'summary.pkl'), 'wb'))


if __name__ == '__main__':
    main()
