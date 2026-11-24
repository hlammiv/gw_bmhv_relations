"""Track L7 (J9b) analysis.  Reads res_<func><kin><scheme><cls>.pkl (run.py).
 (a) validation at eta^0 (phat = 0 part) against independent earlier codes:
     pure-gauge colours: calc/trackL6/res_*.pkl (BMHV full functions S, V kin 1, 2, Rbar c psi kin 1, 2);
     S2 colours: calc/refL5/vertex_{1,2}.pkl (vertex, both schemes), calc/refL5/se2.pkl (self-energy C2 S2);
     poles at xi = 1 against KS 2504.06080 Sec. 4.1 (fermion self-energy, Rbar c psi, vertex; C_A = 2) and the
     ghost S2 pole of E8;
 (b) locality at O(eta), eta = phat^2/p^2: the O(eta) coefficients of the BMHV fermion functions (two loops incl.
     one-loop counterterm graphs; no two-loop counterterm) must be pole free, because no local operator of
     dimension <= 4 with this field content has an evanescent Dirac/Lorentz structure between right-handed
     spinors (psibar_R gammahat psi_R = 0, gammabar.Ghat = 0); one loop: finite;
 (c) ghost self-energy, S2 colours: Pi = pbar^2 X + phat^2 Y (local evanescent structure cbar dhat^2 c allowed);
     X, Y poles; KS: the S2 part is cbar boxbar c only, i.e. Y_pole = 0;
 (d) Slavnov-Taylor identity (1+Pi_c)(A+B) = (1+Sigma)(1+R) at psibar(p)G(p)psi(0), S2 colours, eta^0: exact in
     NDR; BMHV violation compared with K + B of E11/E14 (C2 S2: K, B = 0; CA S2: K + B);
 (e) prints the finite O(eta) parts."""
import os, sys, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, xi, L, C2, CA, S2, z2, z3 = sp.symbols('ep xi L C2 CA S2 z2 z3')
R = sp.Rational
PCOL = {'C2^2': (C2 ** 2), 'C2CA': (C2 * CA), 'CA^2': (CA ** 2)}
SCOL = {'C2S2': C2 * S2, 'CAS2': CA * S2}
OK = []


def check(label, cond):
    OK.append(bool(cond))
    print('  [%s] %s' % ('PASS' if cond else 'FAIL', label))


def load(tag, d=HERE):
    return pickle.load(open(os.path.join(d, 'res_%s.pkl' % tag), 'rb'))


def cc(x, mon):
    """coefficient of a colour monomial (exact powers of C2, CA, S2)"""
    x = sp.expand(x)
    pw = sp.Poly(mon, C2, CA, S2).monoms()[0]
    out = 0
    for t in sp.Add.make_args(x):
        if sp.Poly(t, C2, CA, S2).monoms()[0] == pw:
            out += t / mon
    return sp.expand(out)


def pole(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] < 0))


def fin(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] == 0))


def ser0(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] <= 0))


def show(x):
    return sp.collect(sp.expand(x), [ep, L], sp.factor)


def main():
    tags = ['S1BP', 'V1BP', 'V2BP', 'R1BP', 'R2BP'] + [f + s + 'S' for f in ('S1', 'V1', 'V2', 'R1', 'R2', 'G1') for s in 'NB']
    D = {t: load(t) for t in tags}
    two = lambda t, k, c: cc(D[t]['two'].get(k, 0), c)
    one = lambda t, k, c: cc(D[t]['one'].get(k, 0), c)
    # ------------------------------------------------------------------ (a)
    print('=== (a) validation at eta^0 against independent codes')
    L6 = os.path.join(HERE, '..', 'trackL6')
    for t6, t7, keys in (('S1B', 'S1BP', {'S': 'S0'}), ('V1B', 'V1BP', {'A': 'A0', 'B': 'B0'}),
                         ('V2B', 'V2BP', {'A': 'A0', 'B': 'B0'}), ('R1B', 'R1BP', {'S': 'S0'}), ('R2B', 'R2BP', {'S': 'S0'})):
        r6 = load(t6, L6)
        for o in ('one', 'two'):
            for k6, k7 in keys.items():
                diff = sp.expand(r6[o][k6] - D[t7][o][k7])
                check('pure gauge %s %s %s(eta^0) = trackL6 %s (full function, all colours)' % (t7, o, k7, k6), diff == 0)
    for kin in (1, 2):
        rv = pickle.load(open(os.path.join(HERE, '..', 'refL5', 'vertex_%d.pkl' % kin), 'rb'))['col']
        for s in 'NB':
            for cn, mon in SCOL.items():
                A5, B5 = rv[(s, cn)]
                dA = sp.expand(ser0(A5) - two('V%d%sS' % (kin, s), 'A0', mon))
                dB = sp.expand(ser0(B5) - two('V%d%sS' % (kin, s), 'B0', mon))
                check('S2 vertex kin %d %s %s: A, B (eta^0) = refL5 vertex_%d.pkl' % (kin, s, cn, kin), dA == 0 and dB == 0)
    se5 = pickle.load(open(os.path.join(HERE, '..', 'refL5', 'se2.pkl'), 'rb'))
    for s in 'NB':
        r5 = ser0(se5[('-5/6', s, 'se')])
        mine = two('S1%sS' % s, 'S0', C2 * S2)
        check('S2 self-energy %s C2S2 (eta^0) = refL5 se2.pkl (sign convention: refL5 = -ours? %s)' % (
            s, sp.expand(r5 + mine) == 0), sp.expand(r5 - mine) == 0 or sp.expand(r5 + mine) == 0)
    print('  KS 2504.06080 Sec. 4.1 divergent counterterms at xi = 1 (C_A = 2; function poles = KS coefficients):')
    ksS = {C2 ** 2: -R(1, 2) / ep ** 2 - R(7, 12) / ep, C2 * CA: -1 / ep ** 2 + R(107, 36) / ep, C2 * S2: -R(1, 9) / ep}
    for mon, v in ksS.items():
        t = 'S1BS' if mon.has(S2) else 'S1BP'
        check('fermion self-energy pole %s at xi=1 = KS: %s' % (mon, show(pole(two(t, 'S0', mon)).subs(xi, 1))),
              sp.expand(pole(two(t, 'S0', mon)).subs(xi, 1) - v) == 0)
    ksV = {C2 ** 2: -R(1, 2) / ep ** 2 - R(17, 12) / ep, C2 * CA: -2 / ep ** 2 + R(10, 9) / ep,
           CA ** 2: -R(17, 8) / ep ** 2 + R(67, 48) / ep, C2 * S2: R(1, 9) / ep, CA * S2: R(1, 4) / ep ** 2 - R(8, 9) / ep}
    for kin in (1, 2):
        for mon, v in ksV.items():
            t = 'V%dBS' % kin if mon.has(S2) else 'V%dBP' % kin
            check('vertex kin %d pole %s at xi=1 = KS: %s' % (kin, mon, show(pole(two(t, 'A0', mon)).subs(xi, 1))),
                  sp.expand(pole(two(t, 'A0', mon)).subs(xi, 1) - v) == 0)
    # KS Rbar c psi: i g^5 (-5/(2 ep^2) + S2/(9 ep) - C2/(3 ep)) with C_A = 2  ->  per colour structure:
    ksR = {CA ** 2: -R(5, 8) / ep ** 2, C2 * CA: -R(1, 6) / ep, CA * S2: R(1, 18) / ep, C2 ** 2: 0, C2 * S2: 0}
    for kin in (1, 2):
        sgn = None
        for mon, v in ksR.items():
            t = 'R%dBS' % kin if mon.has(S2) else 'R%dBP' % kin
            pv = sp.expand(pole(two(t, 'S0', mon)).subs(xi, 1))
            print('    Rbar c psi kin %d pole %s at xi=1: %s (KS %s)' % (kin, mon, show(pv), v))
        tot = sum(pole(two('R%dBP' % kin, 'S0', mon)).subs(xi, 1) * mon for mon in (CA ** 2, C2 * CA, C2 ** 2)) + \
            sum(pole(two('R%dBS' % kin, 'S0', mon)).subs(xi, 1) * mon for mon in (CA * S2, C2 * S2))
        ks = sum(v * mon for mon, v in ksR.items())
        check('Rbar c psi kin %d poles at xi=1 = KS up to the overall sign of the source normalization (sign %s)' % (
            kin, '+' if sp.expand(tot - ks) == 0 else '-'), sp.expand(tot - ks) == 0 or sp.expand(tot + ks) == 0)
    gp = pole(two('G1BS', 'S0', CA * S2))
    print('  BMHV ghost S2 pole (eta^0, coefficient of pbar^2): %s' % show(gp))
    check('ghost C_A S2 pole at xi=1 = E8 (-1/(4ep^2) + 23/(36ep), up to sign)',
          sp.expand(gp.subs(xi, 1) - (-R(1, 4) / ep ** 2 + R(23, 36) / ep)) == 0 or sp.expand(gp.subs(xi, 1) + (-R(1, 4) / ep ** 2 + R(23, 36) / ep)) == 0)
    # ------------------------------------------------------------------ (b)
    print('=== (b) locality of the O(eta) parts of the BMHV fermion functions (eta = phat^2/p^2)')
    FUN = [('S1BP', ('S1',), PCOL), ('S1BS', ('S1',), SCOL), ('R1BP', ('S1',), PCOL), ('R2BP', ('S1',), PCOL),
           ('R1BS', ('S1',), SCOL), ('R2BS', ('S1',), SCOL),
           ('V1BP', ('A1', 'B1', 'C0'), PCOL), ('V2BP', ('A1', 'B1', 'C0'), PCOL),
           ('V1BS', ('A1', 'B1', 'C0'), SCOL), ('V2BS', ('A1', 'B1', 'C0'), SCOL)]
    for t, keys, cols in FUN:
        for k in keys:
            for cn, mon in cols.items():
                x = two(t, k, mon)
                check('%s two loops %s [%s]: no pole' % (t, k, cn), pole(x) == 0)
        if t.endswith('P'):
            for k in keys:
                for mon in (C2, CA):
                    x = one(t, k, mon)
                    check('%s one loop %s [%s]: no pole' % (t, k, mon), pole(x) == 0)
    print('  non-triviality: graphs with an O(eta) pole (individual graphs, two-loop order):')
    for t, keys, cols in FUN:
        nz = [lab for lab, order, v in D[t]['diag'] if order == 2 and any(pole(v.get(k, 0)) != 0 for k in keys)]
        print('    %s: %d of %d graphs have O(eta) poles' % (t, len(nz), sum(1 for d in D[t]['diag'] if d[1] == 2)))
    for t in ('V1BP', 'V2BP', 'V1BS', 'V2BS'):
        cols = PCOL if t.endswith('P') else SCOL
        for cn, mon in cols.items():
            check('%s B0 [%s] (pbar^mu pbar-slash at eta^0): no pole' % (t, cn), pole(two(t, 'B0', mon)) == 0)
    for t in ('S1NS', 'V1NS', 'V2NS', 'R1NS', 'R2NS', 'G1NS'):
        check('%s: NDR has no eta dependence (keys %s)' % (t, sorted(D[t]['two'])), all(k.endswith('0') for k in D[t]['two']))
    # ------------------------------------------------------------------ (c)
    print('=== (c) ghost self-energy at O(eta), S2 colours: Pi/(i p^2) = X (1-eta) + Y eta')
    g0, g1 = two('G1BS', 'S0', CA * S2), two('G1BS', 'S1', CA * S2)
    X, Y = g0, sp.expand(g0 + g1)
    print('  X (pbar^2) pole = %s' % show(pole(X)))
    print('  Y (phat^2) pole = %s' % show(pole(Y)))
    print('  Y finite = %s' % show(fin(Y)))
    check('ghost: X and Y poles free of L (local)', not pole(X).has(L) and not pole(Y).has(L))
    check('ghost: Y pole at xi = 1 vanishes (KS: S2 part is cbar boxbar c only)', sp.expand(pole(Y).subs(xi, 1)) == 0)
    print('  Y pole at general xi: %s' % show(pole(Y)))
    gN = two('G1NS', 'S0', CA * S2)
    print('  NDR ghost S2 pole: %s' % show(pole(gN)))
    check('ghost X: BMHV - NDR pole = (9xi^2+115)/(288 ep) (trackL2/refL2, trackL_vertices.tex Table, general xi)',
          sp.expand(pole(X) - pole(gN) - (9 * xi ** 2 + 115) / (288 * ep)) == 0)
    # ------------------------------------------------------------------ (d)
    print('=== (d) Slavnov-Taylor identity in the S2 colours at psibar(p)G(p)psi(0), c(p)psi(0), eta^0')
    E11K = {'C2S2': (16779 + 92 * xi - 471 * xi ** 2) / R(43200), 'CAS2': (519 * xi ** 2 + 712 * xi - 16231) / R(86400)}
    E14B = {'C2S2': 0, 'CAS2': -xi * (3 * xi + 277) / R(3456)}
    for s in 'NB':
        for cn, mon in SCOL.items():
            W = fin(two('V2%sS' % s, 'A0', mon) + two('V2%sS' % s, 'B0', mon))
            G = fin(two('G1%sS' % s, 'S0', mon))
            Sg = fin(two('S1%sS' % s, 'S0', mon))
            Rr = fin(two('R2%sS' % s, 'S0', mon))
            v = sp.factor(sp.expand(Sg + Rr - G - W))
            if s == 'N':
                check('NDR %s: (1+Pi_c)(A+B) = (1+Sigma)(1+R) exactly (finite parts incl. L, zeta3)' % cn, v == 0)
            else:
                print('  BMHV %s violation (= K + B + n_cc if local): %s' % (cn, v))
                check('BMHV %s violation is local' % cn, not sp.expand(v).has(L) and not sp.expand(v).has(z3) and not sp.expand(v).has(z2))
                check('BMHV %s violation = K + B of E11/E14' % cn, sp.expand(v - E11K[cn] - E14B[cn]) == 0)
    # ------------------------------------------------------------------ (e)
    print('=== (e) finite O(eta) parts (BMHV; two loops incl. one-loop counterterm graphs; one loop)')
    for t, keys, cols in FUN:
        for k in keys:
            for mon in ((C2, CA) if t.endswith('P') else ()):
                x = one(t, k, mon)
                if x != 0:
                    print('  %s one loop %s [%s] = %s' % (t, k, mon, show(x)))
            for cn, mon in cols.items():
                print('  %s two loops %s [%s] = %s' % (t, k, cn, show(two(t, k, mon))))
    print('summary: %d checks, %d failed' % (len(OK), OK.count(False)))


if __name__ == '__main__':
    main()
