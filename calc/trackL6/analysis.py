"""Track L6 analysis.  Reads res_*.pkl (run.py) and
  (a) validates the generator against calc/trackL4/fvertex4.pkl (self-energy and zero-gluon-momentum vertex, full
      functions, both schemes) and calc/refL4/rc.pkl (Rbar c psi, two kinematics);
  (b) NDR: the Slavnov-Taylor identity (1+G)(A+B) = (1+S)(1+R) at psibar(p) G(p) psi(0), c(p) psi(0), two loops;
  (c) conversion remainders Delta_{psibar G psi} at psibar(p) G(p) psi(0) for C2^2, C2 CA, CA^2 (locality: no L,
      zeta3, zeta2; no p^mu pslash structure) and comparison with the zero-gluon-momentum values (E14);
  (d) BMHV: the Slavnov-Taylor identity at nonzero gluon momentum fixes K + B; comparison with E14.
Conventions: Delta^(2) = [F_B - F_N - Delta^(1) F_N^(1)]_fin - (Delta^(1))^2/2 (pure-gauge colours: z_g^(1) =
z_xi^(1) = 0), z_psi^(1) = (7+5xi)/6 C2; finite counterterms -K a^2 psibar i dbar-slash P_R psi, -B a^2 Rbar s psi."""
import os, sys, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, xi, L, C2, CA, z2, z3 = sp.symbols('ep xi L C2 CA z2 z3')
R = sp.Rational
COLS = {'C2^2': (2, 0), 'C2CA': (1, 1), 'CA^2': (0, 2)}
COL1 = {'C2': (1, 0), 'CA': (0, 1)}
OK = []


def check(label, cond):
    OK.append(bool(cond))
    print('  [%s] %s' % ('PASS' if cond else 'FAIL', label))


def load(tag):
    return pickle.load(open(os.path.join(HERE, 'res_%s.pkl' % tag), 'rb'))


def cc(x, ab):
    x = sp.expand(x)
    return sp.expand(x.coeff(C2, ab[0]).coeff(CA, ab[1]))


def pole(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] < 0))


def fin(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] == 0))


def local(x):
    x = sp.expand(x)
    return not (x.has(L) or x.has(z3) or x.has(z2))


def show(x):
    return sp.collect(sp.expand(x), [ep, L], sp.factor)


def main():
    D = {t: load(t) for t in ('S1N', 'S1B', 'V1N', 'V1B', 'V2N', 'V2B', 'G1N', 'R1N', 'R1B', 'R2N', 'R2B')}
    z1 = (7 + 5 * xi) / 6
    one = lambda t, k, c: cc(D[t]['one'][k], COL1[c])
    two = lambda t, k, c: cc(D[t]['two'][k], COLS[c])
    print('=== full functions (two loops incl. one-loop counterterm graphs; poles not subtracted; ratios to tree)')
    for t in ('S1N', 'S1B', 'V1N', 'V1B', 'V2N', 'V2B', 'G1N', 'R1N', 'R1B', 'R2N', 'R2B'):
        for k in D[t]['one']:
            for c in COL1:
                x = fin(one(t, k, c)) + pole(one(t, k, c))
                if x != 0:
                    print('  %s one loop %s [%s] = %s' % (t, k, c, show(x)))
        for k in D[t]['two']:
            for c in COLS:
                x = two(t, k, c)
                if x != 0:
                    print('  %s two loops %s [%s] = %s' % (t, k, c, show(x)))
    # ------------------------------------------------------------------ (a) validation against trackL4 / refL4
    print('=== (a) validation against calc/trackL4/fvertex4.pkl and calc/refL4/rc.pkl (independent codes)')
    try:
        fv = pickle.load(open(os.path.join(HERE, '..', 'trackL4', 'fvertex4.pkl'), 'rb'))
        tr = {sp.Symbol('eps'): ep, sp.pi: sp.sqrt(6 * z2)}
        for s in 'NB':
            for c in COLS:
                ref = sp.expand(sp.sympify(fv[s]['se2'].get(c, (0, 0))[0]).subs(tr))
                check('self-energy %s %s = trackL4 (full function)' % (s, c), sp.expand(two('S1' + s, 'S', c) - ref) == 0)
                for n, k in enumerate('AB'):
                    ref = sp.expand(sp.sympify(fv[s]['v2'].get(c, (0, 0))[n]).subs(tr))
                    check('vertex psibar(p)G(0)psi(p) %s %s %s = trackL4 (full function)' % (s, c, k),
                          sp.expand(two('V1' + s, k, c) - ref) == 0)
    except Exception as e:      # pragma: no cover
        print('  trackL4 pickle not usable:', e)
        OK.append(False)
    try:
        rc = pickle.load(open(os.path.join(HERE, '..', 'refL4', 'rc.pkl'), 'rb'))
        tr = {sp.Symbol('ep'): ep, sp.Symbol('xi'): xi, sp.Symbol('L'): L, sp.Symbol('z2'): z2, sp.Symbol('z3'): z3}
        for kin in (1, 2):
            for s in 'NB':
                tot = {}
                for nm, d in rc[(kin, s)]['per'].items():
                    for c, v in d.items():
                        tot[c] = sp.expand(tot.get(c, 0) + sp.sympify(v).subs(tr))
                for c in ('C2CA', 'CA^2'):
                    check('Rbar c psi kin %d %s %s = refL4 (full function)' % (kin, s, c),
                          sp.expand(two('R%d%s' % (kin, s), 'S', c) - tot.get(c, 0)) == 0)
                check('Rbar c psi kin %d %s: no C2^2' % (kin, s), two('R%d%s' % (kin, s), 'S', 'C2^2') == 0)
    except Exception as e:      # pragma: no cover
        print('  refL4 pickle not usable:', e)
        OK.append(False)
    # ------------------------------------------------------------------ one loop
    print('=== one loop')
    check('NDR self-energy xi/eps + xi(1-L)', sp.expand(fin(one('S1N', 'S', 'C2')) + pole(one('S1N', 'S', 'C2')) - (xi / ep + xi * (1 - L))) == 0)
    check('BMHV - NDR self-energy + (5+xi)/6 = z_psi', sp.expand(fin(one('S1B', 'S', 'C2') - one('S1N', 'S', 'C2')) + (5 + xi) / 6 - z1) == 0)
    for kin in (1, 2):
        dA = {c: fin(one('V%dB' % kin, 'A', c) - one('V%dN' % kin, 'A', c)) for c in COL1}
        dB = {c: fin(one('V%dB' % kin, 'B', c) - one('V%dN' % kin, 'B', c)) for c in COL1}
        check('kin %d: BMHV - NDR vertex = z_psi on A[C2], 0 on A[CA], B[C2], B[CA]' % kin,
              sp.expand(dA['C2'] - z1) == 0 and dA['CA'] == 0 and dB['C2'] == 0 and dB['CA'] == 0)
        check('kin %d: Rbar c psi BMHV - NDR = xi/4 C_A (BM finite counterterm -xi C_A/4)' % kin,
              sp.expand(fin(one('R%dB' % kin, 'S', 'CA') - one('R%dN' % kin, 'S', 'CA')) - xi / 4) == 0)
    # renormalised one-loop functions (MSbar; BMHV incl. BM's finite counterterms)
    f1 = {}
    for s in 'NB':
        f1[s] = dict(S={'C2': fin(one('S1' + s, 'S', 'C2')) + ((5 + xi) / 6 if s == 'B' else 0), 'CA': 0},
                     G={'C2': 0, 'CA': fin(one('G1N', 'S', 'CA'))},
                     R={'C2': 0, 'CA': fin(one('R2' + s, 'S', 'CA')) - (xi / 4 if s == 'B' else 0)},
                     A={c: fin(one('V2' + s, 'A', c)) for c in COL1}, B={c: fin(one('V2' + s, 'B', c)) for c in COL1})
        f1[s]['W'] = {c: sp.expand(f1[s]['A'][c] + f1[s]['B'][c]) for c in COL1}
        for c in COL1:
            check('%s one-loop Slavnov-Taylor identity at psibar(p)G(p)psi(0), %s: (A+B) + G = S + R' % (s, c),
                  sp.expand(f1[s]['W'][c] + f1[s]['G'][c] - f1[s]['S'][c] - f1[s]['R'][c]) == 0)

    def prod1(s, X, Y, c):
        """colour component c of the product of two renormalised one-loop functions"""
        a, b = COLS[c]
        tot = 0
        for c1, (a1, b1) in COL1.items():
            for c2, (a2, b2) in COL1.items():
                if (a1 + a2, b1 + b2) == (a, b):
                    tot += f1[s][X][c1] * f1[s][Y][c2]
        return sp.expand(tot)

    # ------------------------------------------------------------------ poles: kinematics independence
    print('=== poles')
    for s in 'NB':
        for c in COLS:
            p1, p2 = pole(two('V1' + s, 'A', c)), pole(two('V2' + s, 'A', c))
            check('%s %s: vertex poles equal in both kinematics (no IR pole from psi(0)): %s' % (s, c, show(p2)),
                  sp.expand(p1 - p2) == 0 and pole(two('V2' + s, 'B', c)) == 0)
    ks = {'C2^2': -R(1, 2) / ep ** 2 - R(17, 12) / ep, 'C2CA': -2 / ep ** 2 + R(10, 9) / ep, 'CA^2': -R(17, 8) / ep ** 2 + R(67, 48) / ep}
    for c in COLS:
        check('BMHV vertex poles at xi=1, psibar(p)G(p)psi(0), %s = KS 2504.06080 Sec. 4.1 Fermion-Gauge Boson Vertex (C_A=2)' % c,
              sp.expand(pole(two('V2B', 'A', c)).subs(xi, 1) - ks[c]) == 0)
    # ------------------------------------------------------------------ (b) NDR Slavnov-Taylor identity, two loops
    print('=== (b) NDR Slavnov-Taylor identity at two loops: G2 + W2 + G1 W1 = S2 + R2 + S1 R1  (W = A + B)')
    sti = {}
    for s in 'NB':
        for c in COLS:
            W2 = fin(two('V2' + s, 'A', c) + two('V2' + s, 'B', c))
            G2 = fin(two('G1N', 'S', c))
            S2 = fin(two('S1' + s, 'S', c))
            R2 = fin(two('R2' + s, 'S', c))
            sti[(s, c)] = sp.expand(S2 + R2 + prod1(s, 'S', 'R', c) - G2 - W2 - prod1(s, 'G', 'W', c))
    for c in COLS:
        check('NDR %s: identity holds for the full finite functions (L, L^2, zeta3 included)' % c, sti[('N', c)] == 0)
    # ------------------------------------------------------------------ (c) conversion remainders
    print('=== (c) conversion remainders at psibar(p) G(p) psi(0)')
    E14V = {'C2^2': -(127 * xi ** 2 + 626 * xi + 14767) / R(2880), 'C2CA': (30073 + 4545 * xi - 42 * xi ** 2) / R(3456),
            'CA^2': -(73 * xi ** 2 + 994 * xi + 8853) / R(7680)}
    E14S = {'C2^2': -(121 * xi ** 2 - 412 * xi + 5651) / R(2880), 'C2CA': (66229 + 12762 * xi - 591 * xi ** 2) / R(17280), 'CA^2': 0}
    E14K = {'C2^2': (3 * xi ** 2 + 519 * xi + 4558) / R(1440), 'C2CA': -(381 * xi ** 2 + 9963 * xi + 84136) / R(17280),
            'CA^2': (73 * xi ** 2 + 994 * xi + 8853) / R(7680)}
    E14B = {'C2^2': 0, 'C2CA': xi * (33 - 17 * xi) / R(576), 'CA^2': xi * (27 - 11 * xi) / R(384)}
    DV = {}
    for kin in (1, 2):
        fA = {c: fin(one('V%dN' % kin, 'A', c)) for c in COL1}
        fB = {c: fin(one('V%dN' % kin, 'B', c)) for c in COL1}
        comp = {'C2^2': (z1 * fA['C2'], z1 * fB['C2']), 'C2CA': (z1 * fA['CA'], z1 * fB['CA']), 'CA^2': (0, 0)}
        half = {'C2^2': z1 ** 2 / 2, 'C2CA': 0, 'CA^2': 0}
        for c in COLS:
            rA = sp.expand(two('V%dB' % kin, 'A', c) - two('V%dN' % kin, 'A', c) - comp[c][0])
            rB = sp.expand(two('V%dB' % kin, 'B', c) - two('V%dN' % kin, 'B', c) - comp[c][1])
            DV[(kin, c)] = sp.factor(fin(rA) - half[c])
            print('  kin %d %-5s composition A: %s ; B: %s' % (kin, c, show(comp[c][0]), show(comp[c][1])))
            print('  kin %d %-5s Delta_psiGpsi = %s ; BMHV - NDR pole %s ; B remainder %s' % (kin, c, DV[(kin, c)], sp.factor(pole(rA)), rB))
            check('kin %d %s: A remainder free of L, zeta3, zeta2' % (kin, c), local(rA))
            check('kin %d %s: p^mu pslash remainder = 0' % (kin, c), rB == 0)
            check('kin %d %s: Delta_psiGpsi = E14 zero-momentum value' % (kin, c), sp.expand(DV[(kin, c)] - E14V[c]) == 0)
    DS = {}
    for c in COLS:
        comp = z1 * fin(one('S1N', 'S', 'C2')) if c == 'C2^2' else 0
        rS = sp.expand(two('S1B', 'S', c) - two('S1N', 'S', c) - comp)
        DS[c] = sp.factor(fin(rS) - (z1 ** 2 / 2 if c == 'C2^2' else 0))
        check('%s: self-energy remainder local, Delta_psipsi = %s = E14/E12' % (c, DS[c]), local(rS) and sp.expand(DS[c] - E14S[c]) == 0)
        K = sp.factor(DS[c] - DV[(2, c)])
        print('  K[%s] from psibar(p)G(p)psi(0) = %s ; xi=1: %s' % (c, K, K.subs(xi, 1)))
        check('K[%s] from the nonzero-momentum vertex = E14' % c, sp.expand(K - E14K[c]) == 0)
    DR = {}
    for kin in (1, 2):
        for c in COLS:
            rR = sp.expand(two('R%dB' % kin, 'S', c) - two('R%dN' % kin, 'S', c))       # composition 0: Delta^(1) = 0
            DR[(kin, c)] = sp.factor(fin(rR))
            check('Rbar c psi kin %d %s: remainder local = E14 B value %s' % (kin, c, DR[(kin, c)]),
                  local(rR) and sp.expand(DR[(kin, c)] - E14B[c]) == 0)
    # ------------------------------------------------------------------ (d) BMHV Slavnov-Taylor identity
    print('=== (d) BMHV Slavnov-Taylor identity at psibar(p) G(p) psi(0), c(p) psi(0):')
    print('        G2 + W2 + G1 W1 = (S2 - K) + (R2 - B) + S1 R1   =>   K + B = S2 + R2 + S1 R1 - G2 - W2 - G1 W1')
    for c in COLS:
        kb = sp.factor(sti[('B', c)])
        print('  %-5s K + B = %s ; xi=1: %s' % (c, kb, sp.expand(sti[('B', c)]).subs(xi, 1) if local(sti[('B', c)]) else 'non-local'))
        check('BMHV %s: violation of the identity is a constant (no L, zeta3, zeta2)' % c, local(sti[('B', c)]))
        check('BMHV %s: K + B = E14 (K[%s] + B[%s])' % (c, c, c), sp.expand(sti[('B', c)] - E14K[c] - E14B[c]) == 0)
    # transverse part: the vertex counterterm is fixed independently of the kinetic one
    print('=== transverse and longitudinal parts of the vertex remainder (kin 2)')
    for c in COLS:
        print('  %-5s Delta[A] = %s ; Delta[A+B] = %s (B remainder 0)' % (c, DV[(2, c)], DV[(2, c)]))
    print('summary: %d checks, %d failed' % (len(OK), OK.count(False)))


if __name__ == '__main__':
    main()
