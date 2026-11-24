"""refSC6 analysis of gg.py output.  Pi = -i D; decomposition (p_M^2 conventions pbar^2 = -1, phat^2 = -eta):
  Pi = cgb gbar + cgh ghat + cbb pbar pbar + chh phat phat + cbh (pbar phat + phat pbar)
  contractions: Pgb = 4 cgb - cbb ; Pbb = -cgb + cbb ; Pgh = (d-4) cgh - eta chh ; Phh = -eta cgh + eta^2 chh ;
                Pbh = eta cbh.
  T = cgb|eta^0, N = (cbb - cgb)|eta^0 ; a3 = cgb|eta, a4 = cgh|eta^0, a5 = cgh|eta, a6 = chh|eta^0, a7 = cbh|eta^0."""
import os, sys, pickle
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gg

ep, xi, eta, C2, CA, S2, L, z3 = sp.symbols('ep xi eta C2 CA S2 L z3')
I = sp.I
R = sp.Rational
NP = [0, 0]


def check(nm, c):
    NP[0 if c else 1] += 1
    print('  [%s] %s' % ('PASS' if c else 'FAIL', nm))


def z(x):
    return sp.simplify(sp.expand(x)) == 0


def load(names, mode, withL=True):
    tot = {}
    for nm in names:
        Lp = gg.graphs(mode)[nm]['L']
        r = gg.run(nm, mode)
        f = sp.exp(-Lp * ep * L) if withL else 1
        for k, v in r.items():
            tot[k] = tot.get(k, 0) + v * f
    return tot


def ser(x, n=0):
    return sp.expand(sp.series(sp.expand(x), ep, 0, n + 1).removeO())


def trunc(x, k):
    x = sp.expand(x)
    return sum(x.coeff(eta, j) * eta ** j for j in range(k + 1))


def decomp(P, mode):
    if mode == 'ndr':
        d = 4 - 2 * ep
        Pg, Pp = -I * P['XPg'], -I * P['XPbb']
        cg = (Pg + Pp) / (d - 1)
        return {'cgb': cg, 'cbb': Pp + cg}
    d = 4 - 2 * ep
    Pgb, Pbb = trunc(-I * P['XPgb'], 1), trunc(-I * P['XPbb'], 1)
    Pgh, Phh = trunc(-I * P['XPgh'], 1), trunc(-I * P['XPhh'], 2)
    Pbh, Phb = trunc(-I * P['XPbh'], 1), trunc(-I * P['XPhb'], 1)
    cgb = (Pgb + Pbb) / 3
    cbb = Pbb + cgb
    # Pgh = (d-4) cgh - eta chh ; Phh/eta = -cgh + eta chh  =>  Pgh + Phh/eta = (d-5) cgh
    cgh = sp.expand(sp.expand(Pgh + sp.expand(Phh / eta)) / (d - 5))
    chh = sp.expand(sp.expand(Phh / eta + cgh) / eta)
    return {'cgb': cgb, 'cbb': cbb, 'cgh': cgh, 'chh': chh, 'cbh': sp.expand(Pbh / eta),
            'chb': sp.expand(Phb / eta)}


def poles(x):
    x = sp.expand(x)
    return sp.expand(sum(x.coeff(ep, -k) * ep ** (-k) for k in (1, 2, 3, 4)))


def fin(x):
    return sp.expand(sp.expand(x).coeff(ep, 0))


def col(x, m):
    x = sp.expand(x)
    return sp.expand(sp.Poly(x, C2, CA, S2).coeff_monomial(m))


if __name__ == '__main__':
    print('=== refSC6: BMHV GG, S2 colours, two loops, Taylor in phat (own code)\n')
    print('--- one loop')
    n1 = decomp(load(['B1'], 'ndr'), 'ndr')
    T1n = ser(n1['cgb'], 1); N1n = ser(n1['cbb'] - n1['cgb'], 1)
    print('   NDR bubble T =', sp.collect(ser(T1n, 0), [ep, L]), '  N =', N1n)
    check('NDR one-loop fermion bubble T pole = +2 S2/(3ep) (worker/L8 sign convention), N = 0',
          z(poles(T1n) - 2 * S2 / (3 * ep)) and z(N1n))
    b1 = decomp(load(['B1'], 'bm'), 'bm')
    cg = ser(b1['cgb'], 1); cb = ser(b1['cbb'], 1)
    ctg = sp.expand(S2 * (-(R(2, 3) / ep - R(5, 6)) - eta / (3 * ep) - R(1, 3)))
    ctb = sp.expand(-S2 * (R(2, 3) / ep - R(5, 6)))
    print('   BMHV bubble a3 =', sp.collect(cg.coeff(eta, 1), ep), '; N =', sp.expand(cb.coeff(eta, 0) - cg.coeff(eta, 0)))
    check('BMHV bubble: a3 pole S2/(3ep); a4..a7 pole free', z(poles(cg.coeff(eta, 1)) - S2 / (3 * ep)) and
          all(z(poles(ser(b1[k], 0))) for k in ('cgh', 'chh', 'cbh')))
    TB = cg.coeff(eta, 0) + ctg.coeff(eta, 0); NB = cb.coeff(eta, 0) + ctb - TB
    Tn = T1n.coeff(ep, 0)
    check('BMHV(+BM ct) - NDR(MSbar) one loop: T = 5/6 S2, N = 0, a3 pole cancelled',
          z(ser(TB, 0) - (Tn + R(5, 6) * S2)) and z(ser(NB, 0)) and z(poles(cg.coeff(eta, 1) + ctg.coeff(eta, 1))))

    print('\n--- two loops (two-loop graphs + one-loop counterterm graphs)')
    names = ['G1', 'G2', 'G3', 'G4', 'G6', 'C1', 'C3', 'C4', 'C6', 'C7']
    P = load(names, 'bm')
    D = decomp(P, 'bm')
    T = ser(D['cgb']).coeff(eta, 0); N = sp.expand(ser(D['cbb']).coeff(eta, 0) - T)
    a = {3: ser(D['cgb']).coeff(eta, 1), 4: ser(D['cgh']).coeff(eta, 0), 5: ser(D['cgh']).coeff(eta, 1),
         6: ser(D['chh']).coeff(eta, 0), 7: ser(D['cbh']).coeff(eta, 0)}
    check('cbh = chb (pbar phat symmetric)', z(ser(D['cbh']).coeff(eta, 0) - ser(D['chb']).coeff(eta, 0)))
    check('non-local probe cbb|eta pole free (C2S2, CAS2)', z(poles(ser(D['cbb']).coeff(eta, 1))))
    out = {}
    for c, mon in (('C2S2', C2 * S2), ('CAS2', CA * S2)):
        t, nn = col(T, mon), col(N, mon)
        print('   %s T poles %s | N poles %s | N fin %s' % (c, sp.factor(poles(t)), sp.factor(poles(nn)),
                                                              sp.factor(fin(nn))))
        out[(c, 'T')] = t; out[(c, 'N')] = nn
        for j in range(3, 8):
            v = col(a[j], mon)
            out[(c, j)] = v
            print('   %s a%d poles %s' % (c, j, sp.factor(poles(v))))
            print('        fin %s' % sp.collect(fin(v), L))
    REF = {('C2S2', 'T'): 2 * (2 + xi) / (9 * ep), ('C2S2', 'N'): 0,
           ('CAS2', 'T'): -(2 * xi + 3) / (6 * ep ** 2) + (3 * xi ** 2 - xi + 90) / (72 * ep),
           ('CAS2', 'N'): (4 * xi + 13) / (36 * ep),
           ('C2S2', 3): xi / (6 * ep ** 2) + (26 * xi - 43) / (72 * ep),
           ('CAS2', 3): -(31 * xi + 95) / (144 * ep ** 2) + (360 * xi ** 2 - 3787 * xi + 4717) / (8640 * ep),
           ('CAS2', 4): -(4 * xi ** 2 - 9 * xi + 109) / (144 * ep ** 2) + (620 * xi ** 2 + 549 * xi + 15311) / (8640 * ep),
           ('CAS2', 5): -(xi ** 2 - 2 * xi - 10) / (36 * ep ** 2) + (155 * xi ** 2 + 218 * xi - 1958) / (2160 * ep),
           ('CAS2', 6): -(xi - 5) * (xi + 2) / (36 * ep ** 2) + (155 * xi ** 2 + 159 * xi - 1874) / (2160 * ep),
           ('CAS2', 7): -(xi ** 2 + 44) / (72 * ep ** 2) + (49 * xi ** 2 - 99 * xi + 1163) / (864 * ep)}
    print()
    for c in ('C2S2', 'CAS2'):
        for j in ('T', 'N', 3, 4, 5, 6, 7):
            pv = poles(out[(c, j)])
            check('%s %s poles local (no L)' % (c, j), L not in pv.free_symbols)
            check('%s %s poles = index/L8 value %s' % (c, j, REF.get((c, j), 0)), z(pv - REF.get((c, j), 0)))
    check('CAS2 N_fin = -(73+67xi)/1080 (E10)', z(fin(out[('CAS2', 'N')]) + (73 + 67 * xi) / R(1080)))
    check('C2S2 N_fin = (17+5xi)/48 (E10)', z(fin(out[('C2S2', 'N')]) - (17 + 5 * xi) / R(48)))
    # finite parts vs calc/trackL8/analysis.out section (c) (L8 expands at fixed p^2, here fixed pbar^2:
    # f(pbar^2 + phat^2) => a3^L8 = a3 - d a1/dL, a5^L8 = a5 - d a4/dL, others unchanged), typed in from that file
    FL8 = {('C2S2', 3): -L**2*xi/6 - L*(12*xi - 13)/36 - (57024*xi*z3 - 81188*xi - 8640*z3 + 17635)/R(30240),
           ('CAS2', 3): L**2*(31*xi + 95)/144 - L*(140*xi**3 + 380*xi**2 + 6413*xi + 13077)/4320
           - (-313600*xi**3 + 1036800*xi**2*z3 - 2131600*xi**2 - 3732480*xi*z3 - 3015891*xi - 207360*z3 - 10479379)/R(3628800),
           ('CAS2', 4): L**2*(4*xi**2 - 9*xi + 109)/144 - L*(100*xi**3 + 400*xi**2 - 1391*xi + 18891)/4320
           + (32000*xi**3 + 39100*xi**2 - 362731*xi + 3704831)/R(518400),
           ('CAS2', 5): L**2*(xi**2 - 2*xi - 10)/36 - L*(50*xi**3 + 215*xi**2 - 457*xi - 2583)/1080
           + (16000*xi**3 + 48975*xi**2 - 128412*xi - 751688)/R(129600),
           ('CAS2', 6): L**2*(xi - 5)*(xi + 2)/36 - L*(70*xi**3 + 105*xi**2 - 1341*xi - 2014)/1080
           + (22400*xi**3 + 18575*xi**2 - 457461*xi - 472114)/R(129600),
           ('CAS2', 7): L**2*(xi**2 + 44)/72 - L*(10*xi**3 + 29*xi**2 - xi + 1465)/432
           - (-22400*xi**3 + 41472*xi**2*z3 - 73049*xi**2 - 77760*xi*z3 + 90395*xi + 36288*z3 - 1900801)/R(362880)}
    for (c, j), ref in FL8.items():
        mon = {'C2S2': C2 * S2, 'CAS2': CA * S2}[c]
        partner = {3: T, 5: a[4]}.get(j, 0)
        mine = fin(sp.expand(col(a[j], mon) - sp.diff(col(partner, mon), L)))
        check('%s a%d finite part (fixed-p^2 form) = calc/trackL8/analysis.out' % (c, j), z(mine - ref))
    pickle.dump(out, open(os.path.join(gg.HERE, 'ref_results.pkl'), 'wb'))
    print('\nPASS %d  FAIL %d' % tuple(NP))
