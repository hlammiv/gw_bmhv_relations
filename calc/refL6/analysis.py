"""refL6 analysis (own conventions written out; the formulas for the remainder/ST combination follow the definitions
stated in trackL_vertex_momentum.tex / E14, re-implemented here).
Inputs: own res_*.pkl; for comparison only: calc/trackL4/fvertex4.pkl (kin 1, independent code), calc/refL4/rc.pkl
(Rbar c psi at c(p)psi(0), independent referee code), calc/trackL6/res_*.pkl (worker, compared, never imported)."""
import os, sys, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, xi, L, C2, CA, z2, z3 = sp.symbols('ep xi L C2 CA z2 z3')
R = sp.Rational
COLS = {'C2^2': (2, 0), 'C2CA': (1, 1), 'CA^2': (0, 2)}
COL1 = {'C2': (1, 0), 'CA': (0, 1)}
NP = [0, 0]


def check(lbl, ok):
    NP[0 if ok else 1] += 1
    print('  [%s] %s' % ('PASS' if ok else 'FAIL', lbl))


def cc(x, ab):
    return sp.expand(sp.expand(x).coeff(C2, ab[0]).coeff(CA, ab[1]))


def pole(x):
    return sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] < 0))


def fin(x):
    return sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] == 0))


def local(x):
    return not any(sp.expand(x).has(s) for s in (L, z2, z3))


def main():
    D = {t: pickle.load(open(os.path.join(HERE, 'res_%s.pkl' % t), 'rb')) for t in
         ('S1N', 'S1B', 'G1N', 'V1N', 'V1B', 'V2N', 'V2B')}
    one = lambda t, k, c: cc(D[t]['one'][k], COL1[c])
    two = lambda t, k, c: cc(D[t]['two'][k], COLS[c])
    z1 = (7 + 5 * xi) / 6
    print('=== own results, kin 2 (psibar(p) G(p) psi(0)), two-loop order incl. one-loop CT graphs, poles kept')
    for s in 'NB':
        for k in 'AB':
            for c in COLS:
                print('  V2%s %s [%s] = %s' % (s, k, c, sp.collect(two('V2' + s, k, c), [ep, L], sp.factor)))
    print('=== (1) kin 1 and self-energy vs calc/trackL4/fvertex4.pkl (independent code)')
    fv = pickle.load(open(os.path.join(HERE, '..', 'trackL4', 'fvertex4.pkl'), 'rb'))
    tr = {sp.Symbol('eps'): ep, sp.pi: sp.sqrt(6 * z2), sp.Symbol('xi'): xi, sp.Symbol('L'): L, sp.Symbol('z3'): z3}
    for s in 'NB':
        for c in COLS:
            ref = sp.expand(sp.sympify(fv[s]['se2'].get(c, (0, 0))[0]).subs(tr))
            check('SE %s %s two-loop full function = trackL4' % (s, c), sp.expand(two('S1' + s, 'S', c) - ref) == 0)
            for n, k in enumerate('AB'):
                ref = sp.expand(sp.sympify(fv[s]['v2'].get(c, (0, 0))[n]).subs(tr))
                check('V1 %s %s %s two-loop full function = trackL4' % (s, c, k), sp.expand(two('V1' + s, k, c) - ref) == 0)
        for c in COL1:
            ref = fv[s]['v1'].get(c, (0, 0))
            for n, k in enumerate('AB'):
                r = sp.expand(sp.sympify(ref[n]).subs(tr))
                check('V1 %s %s %s one loop (ep^<=0) = trackL4' % (s, c, k),
                      sp.expand(fin(one('V1' + s, k, c)) + pole(one('V1' + s, k, c)) - r) == 0)
    print('=== (2) kin 2 vs worker calc/trackL6/res_V2*.pkl (full functions)')
    for s in 'NB':
        w = pickle.load(open(os.path.join(HERE, '..', 'trackL6', 'res_V2%s.pkl' % s), 'rb'))
        for k in 'AB':
            for c in COLS:
                check('V2 %s %s %s two-loop = worker' % (s, k, c), sp.expand(two('V2' + s, k, c) - cc(w['two'][k], COLS[c])) == 0)
            for c in COL1:
                check('V2 %s %s %s one-loop = worker' % (s, k, c), sp.expand(one('V2' + s, k, c) - cc(w['one'][k], COL1[c])) == 0)
    print('=== (3) one loop')
    check('NDR SE = xi/ep + xi(1-L) + O(ep)', sp.expand(fin(one('S1N', 'S', 'C2')) + pole(one('S1N', 'S', 'C2')) - xi / ep - xi * (1 - L)) == 0)
    check('BMHV - NDR SE finite + (5+xi)/6 = z1', sp.expand(fin(one('S1B', 'S', 'C2') - one('S1N', 'S', 'C2')) + (5 + xi) / 6 - z1) == 0)
    check('ghost SE one-loop pole = -(3-xi)/4 CA', sp.expand(pole(one('G1N', 'S', 'CA')) + (3 - xi) / 4 / ep) == 0)
    for kin in (1, 2):
        for s in 'NB':
            pA = pole(one('V%d%s' % (kin, s), 'A', 'C2')), pole(one('V%d%s' % (kin, s), 'A', 'CA'))
            check('kin %d %s one-loop vertex pole = xi C2 + (3+xi)/4 CA (cancels Z1F)' % (kin, s),
                  sp.expand(pA[0] - xi / ep) == 0 and sp.expand(pA[1] - (3 + xi) / 4 / ep) == 0)
        dA = [fin(one('V%dB' % kin, 'A', c) - one('V%dN' % kin, 'A', c)) for c in COL1]
        dB = [fin(one('V%dB' % kin, 'B', c) - one('V%dN' % kin, 'B', c)) for c in COL1]
        check('kin %d one-loop BMHV-NDR vertex: A[C2] = z1, others 0' % kin,
              sp.expand(dA[0] - z1) == 0 and dA[1] == 0 and dB == [0, 0])
    print('=== (4) remainders at kin 2 (Delta^(2) = [F_B - F_N - z1 F_N^(1)]_fin - z1^2/2)')
    E14V = {'C2^2': -(127 * xi ** 2 + 626 * xi + 14767) / R(2880), 'C2CA': (30073 + 4545 * xi - 42 * xi ** 2) / R(3456),
            'CA^2': -(73 * xi ** 2 + 994 * xi + 8853) / R(7680)}
    E14S = {'C2^2': -(121 * xi ** 2 - 412 * xi + 5651) / R(2880), 'C2CA': (66229 + 12762 * xi - 591 * xi ** 2) / R(17280), 'CA^2': 0}
    E14K = {'C2^2': (3 * xi ** 2 + 519 * xi + 4558) / R(1440), 'C2CA': -(381 * xi ** 2 + 9963 * xi + 84136) / R(17280),
            'CA^2': (73 * xi ** 2 + 994 * xi + 8853) / R(7680)}
    E14B = {'C2^2': 0, 'C2CA': xi * (33 - 17 * xi) / R(576), 'CA^2': xi * (27 - 11 * xi) / R(384)}
    DV = {}
    for kin in (1, 2):
        f1 = {k: {c: fin(one('V%dN' % kin, k, c)) for c in COL1} for k in 'AB'}
        for c in COLS:
            comp = {k: (z1 * f1[k]['C2'] if c == 'C2^2' else z1 * f1[k]['CA'] if c == 'C2CA' else 0) for k in 'AB'}
            half = z1 ** 2 / 2 if c == 'C2^2' else 0
            r = {k: sp.expand(two('V%dB' % kin, k, c) - two('V%dN' % kin, k, c) - comp[k]) for k in 'AB'}
            dA = sp.factor(fin(r['A']) - half)
            dL = sp.factor(fin(r['A'] + r['B']) - half)
            DV[(kin, c)] = dA
            print('  kin %d %-5s Delta[A] = %s ; Delta[A+B] = %s ; B remainder = %s ; BMHV-NDR pole(A) = %s' % (
                kin, c, dA, dL, sp.factor(r['B']), sp.factor(pole(r['A']))))
            check('kin %d %s remainder local' % (kin, c), local(r['A']) and local(r['B']))
            check('kin %d %s B remainder = 0' % (kin, c), r['B'] == 0)
            check('kin %d %s Delta[A] = E14' % (kin, c), sp.expand(dA - E14V[c]) == 0)
    for s in 'NB':
        for c in COLS:
            check('%s %s two-loop vertex poles kin1 = kin2, no pole in B' % (s, c),
                  sp.expand(pole(two('V1' + s, 'A', c)) - pole(two('V2' + s, 'A', c))) == 0 and pole(two('V2' + s, 'B', c)) == 0)
    ks = {'C2^2': -R(1, 2) / ep ** 2 - R(17, 12) / ep, 'C2CA': -2 / ep ** 2 + R(10, 9) / ep, 'CA^2': -R(17, 8) / ep ** 2 + R(67, 48) / ep}
    for c in COLS:
        check('BMHV kin-2 pole at xi=1 %s = KS (4.10) as quoted by worker: %s' % (c, pole(two('V2B', 'A', c)).subs(xi, 1)),
              sp.expand(pole(two('V2B', 'A', c)).subs(xi, 1) - ks[c]) == 0)
    DS = {}
    for c in COLS:
        comp = z1 * fin(one('S1N', 'S', 'C2')) if c == 'C2^2' else 0
        r = sp.expand(two('S1B', 'S', c) - two('S1N', 'S', c) - comp)
        DS[c] = sp.factor(fin(r) - (z1 ** 2 / 2 if c == 'C2^2' else 0))
        check('SE remainder %s local and = E12 vertex-convention z_psi: %s' % (c, DS[c]), local(r) and sp.expand(DS[c] - E14S[c]) == 0)
        K = sp.factor(DS[c] - DV[(2, c)])
        check('K[%s] = Delta_SE - Delta_V(kin2) = %s = E14' % (c, K), sp.expand(K - E14K[c]) == 0)
    print('=== (5) Slavnov-Taylor identity at kin 2 with Rbar c psi from calc/refL4/rc.pkl (c(p) psi(0))')
    rc = pickle.load(open(os.path.join(HERE, '..', 'refL4', 'rc.pkl'), 'rb'))
    trr = {sp.Symbol('ep'): ep, sp.Symbol('xi'): xi, sp.Symbol('L'): L, sp.Symbol('z2'): z2, sp.Symbol('z3'): z3}
    Rf = {}
    for s in 'NB':
        tot = {}
        for nm, dct in rc[(2, s)]['per'].items():
            for c, v in dct.items():
                tot[c] = sp.expand(tot.get(c, 0) + sp.sympify(v).subs(trr))
        r1 = sp.expand(sp.sympify(rc[(2, s)]['one']['CA']).subs(trr))
        Rf[s] = (fin(r1) - (xi / 4 if s == 'B' else 0), {c: fin(tot.get(c, 0)) for c in COLS})
    for s in 'NB':
        S1 = {'C2': fin(one('S1' + s, 'S', 'C2')) + ((5 + xi) / 6 if s == 'B' else 0), 'CA': 0}
        G1 = {'C2': 0, 'CA': fin(one('G1N', 'S', 'CA'))}
        R1 = {'C2': 0, 'CA': Rf[s][0]}
        W1 = {c: fin(one('V2' + s, 'A', c) + one('V2' + s, 'B', c)) for c in COL1}
        for c in COL1:
            check('%s one-loop ST %s: W1 + G1 = S1 + R1' % (s, c), sp.expand(W1[c] + G1[c] - S1[c] - R1[c]) == 0)

        def prod(X, Y, c):
            a, b = COLS[c]
            return sp.expand(sum(X[c1] * Y[c2] for c1, (a1, b1) in COL1.items() for c2, (a2, b2) in COL1.items()
                                 if (a1 + a2, b1 + b2) == (a, b)))
        for c in COLS:
            W2 = fin(two('V2' + s, 'A', c) + two('V2' + s, 'B', c))
            G2 = fin(two('G1N', 'S', c))
            S2 = fin(two('S1' + s, 'S', c))
            v = sp.expand(S2 + Rf[s][1][c] + prod(S1, R1, c) - G2 - W2 - prod(G1, W1, c))
            if s == 'N':
                check('NDR two-loop ST identity %s exact (full functions)' % c, v == 0)
            else:
                print('  BMHV violation %s = %s (xi=1: %s)' % (c, sp.factor(v), v.subs(xi, 1)))
                check('BMHV violation %s local and = K+B of E14' % c, local(v) and sp.expand(v - E14K[c] - E14B[c]) == 0)
    print('=== (6) NDR vertex renormalisation: Landau-gauge identity Z1F = Z2 / Ztilde3 (Ztilde1 = 1 at xi = 0)')
    # Z = 1 + a z^(1) + a^2 z^(2); MSbar Z of a 1PI function = 1 - poles of (two-loop + CT graphs) at that order
    zV1 = {c: -pole(one('V2N', 'A', c)) for c in COL1}
    zS1 = {'C2': -pole(one('S1N', 'S', 'C2')), 'CA': 0}
    zG1 = {'C2': 0, 'CA': -pole(one('G1N', 'S', 'CA'))}
    zV2 = {c: -pole(two('V2N', 'A', c)) for c in COLS}
    zS2 = {c: -pole(two('S1N', 'S', c)) for c in COLS}
    zG2 = {c: -pole(two('G1N', 'S', c)) for c in COLS}
    for c in COLS:
        a, b = COLS[c]
        # (Z2/Zt3)^(2) = Z2^(2) - Zt3^(2) - Z2^(1) Zt3^(1) + (Zt3^(1))^2
        pr = lambda X, Y: sp.expand(sum(X[c1] * Y[c2] for c1, (a1, b1) in COL1.items() for c2, (a2, b2) in COL1.items()
                                        if (a1 + a2, b1 + b2) == (a, b)))
        rhs = sp.expand(zS2[c] - zG2[c] - pr(zS1, zG1) + pr(zG1, zG1))
        lhs = zV2[c]
        print('  Z1F^(2)[%s] = %s' % (c, sp.collect(sp.expand(lhs), ep, sp.factor)))
        check('xi=0: Z1F^(2) = (Z2/Zt3)^(2) [%s]' % c, sp.expand((lhs - rhs).subs(xi, 0)) == 0)
        zt1 = sp.expand(lhs - rhs)          # = Zt1^(2) - Zt1^(1)... (general xi, for the record)
        print('    Z1F - Z2/Zt3 at two loops (general xi, = Zt1-type remainder): %s' % sp.collect(zt1, ep, sp.factor))
    print('summary: %d pass, %d fail' % tuple(NP))


if __name__ == '__main__':
    main()
