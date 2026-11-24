"""Track L4 analysis: tests of fvertex4.pkl and rcpsi.pkl, remainders after conversion, the finite counterterms
K (fermion kinetic) and B (Rbar s psi), comparisons with the literature.  Run: python -I analysis4.py

Conventions as calc/trackL3: Delta^(2) = [F_B - F_N - (2 z_g + z_xi xi d_xi + Delta^(1)) F_N^(1)]_fin - (Delta^(1))^2/2,
one-loop constants z_psi = (7+5xi)/6 C2, z_G = z_xi = z_c = 5/6 S2, z_g = -5/12 S2.  Counterterm forms (as KS/L):
S_fct ⊃ -K a^2 psibar i dbar-slash P_R psi + c_R a^2 S_{Rbar c psi} with c_R = -B (L's -int Rbar B s_d psi)."""
import os
import sys
import pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
X, E, L, z3 = sp.symbols('xi eps L z3')
R = sp.Rational
OK = []


def check(label, cond):
    OK.append((label, bool(cond)))
    print('  [%s] %s' % ('PASS' if cond else 'FAIL', label))


def poles(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.has(E)))


def fin(x):
    return sp.expand(sp.expand(x) - poles(x))


def pc(x, n):
    return sp.expand(sp.expand(x).coeff(E, -n))


def nolog(x):
    x = sp.expand(x)
    return all(sp.expand(x.coeff(s, k)) == 0 for s in (L,) for k in (1, 2, 3)) and not x.has(z3) and not x.has(sp.pi)


def rg_double(z11, beta0, g3):
    """LV convention (gamma = mu^2 dlnZ/dmu^2 = -a d_a z^(1), mu^2 dxi/dmu^2 = -gamma_3 xi): order a^2/eps^2 of Z"""
    return sp.expand((z11 ** 2 - beta0 * z11 - g3 * X * sp.diff(z11, X)) / 2)


def main():
    fv = pickle.load(open(os.path.join(HERE, 'fvertex4.pkl'), 'rb'))
    rc = pickle.load(open(os.path.join(HERE, 'rcpsi.pkl'), 'rb'))
    N, B = fv['N'], fv['B']
    g = lambda d, k: d.get(k, (0, 0))
    z1 = (7 + 5 * X) / 6
    print('=== one loop')
    sN, sB = g(N['se1'], 'C2')[0], g(B['se1'], 'C2')[0]
    check('NDR SE one loop = xi/eps + xi(1-L)', sp.expand(sN - (X / E + X * (1 - L))) == 0)
    check('BMHV - NDR SE one loop (with (5+xi)/6) = z_psi = (7+5xi)/6', sp.expand(fin(sB - sN) + (5 + X) / 6 - z1) == 0)
    vA = {s: {c: g(fv[s]['v1'], c)[0] for c in ('C2', 'CA')} for s in 'NB'}
    vB = {s: {c: g(fv[s]['v1'], c)[1] for c in ('C2', 'CA')} for s in 'NB'}
    check('NDR vertex one-loop poles xi C2 + (3+xi)/4 CA', pc(vA['N']['C2'], 1) == X and sp.expand(pc(vA['N']['CA'], 1) - (3 + X) / 4) == 0)
    check('NDR one-loop Ward identity C2: A = s, B = 2 ds/dL', sp.expand(vA['N']['C2'] - sN) == 0 and sp.expand(vB['N']['C2'] - 2 * sp.diff(sN, L)) == 0)
    check('BMHV-NDR one-loop vertex: C2 part = z_psi, CA part 0, B parts 0',
          sp.expand(fin(vA['B']['C2'] - vA['N']['C2']) - z1) == 0 and sp.expand(vA['B']['CA'] - vA['N']['CA']) == 0
          and sp.expand(vB['B']['C2'] - vB['N']['C2']) == 0 and sp.expand(vB['B']['CA'] - vB['N']['CA']) == 0)
    # ---------------------------------------------------------------- two loops: self-energy and vertex
    cols = ('C2^2', 'C2CA', 'CA^2')
    SE = {s: {c: g(fv[s]['se2'], c)[0] for c in cols} for s in 'NB'}
    VA = {s: {c: g(fv[s]['v2'], c)[0] for c in cols} for s in 'NB'}
    VB = {s: {c: g(fv[s]['v2'], c)[1] for c in cols} for s in 'NB'}
    print('=== two loops: results (units a^2 x colour; ratios to the tree)')
    for s in 'NB':
        for c in cols:
            print('  %s SE %-5s %s' % (s, c, sp.collect(SE[s][c], [E, L], sp.factor)))
        for c in cols:
            print('  %s V  %-5s A = %s ;  B = %s' % (s, c, sp.collect(VA[s][c], [E, L], sp.factor), sp.collect(VB[s][c], [E, L], sp.factor)))
    print('=== NDR tests')
    check('SE C2^2, C2CA reproduce calc/trackL2/twoloop.out (NDR)',
          sp.expand(SE['N']['C2^2'] - (L ** 2 * X ** 2 / 2 - L * (2 * X ** 2 - 3) / 2 - R(5, 8) - R(3, 4) / E - X ** 2 / (2 * E ** 2))) == 0
          and SE['N']['CA^2'] == 0)
    check('SE BMHV C2^2, C2CA reproduce calc/trackL2/twoloop.out',
          sp.expand(SE['B']['C2^2'] - (L ** 2 * X ** 2 / 2 - L * (11 * X ** 2 + 7 * X - 9) / 6 + (3279 * X ** 2 + 6572 * X - 5491) / R(2880)
                                       + (X - 2) * (5 * X + 9) / (24 * E) - X ** 2 / (2 * E ** 2))) == 0
          and sp.expand(SE['B']['C2CA'] - (L ** 2 * X * (X + 3) / 4 - L * (3 * X ** 2 + 14 * X + 25) / 4
                                           - (-18849 * X ** 2 + 51840 * X * z3 - 125082 * X + 51840 * z3 - 243349) / R(17280)
                                           - (3 * X ** 2 - 36 * X - 181) / (72 * E) - X * (X + 3) / (4 * E ** 2))) == 0)
    sN2 = SE['N']['C2^2']
    check('NDR two-loop Ward identity C2^2: A_vertex = s_SE (incl. finite parts)', sp.expand(VA['N']['C2^2'] - sN2) == 0)
    check('NDR two-loop Ward identity C2^2: B_vertex = 2 ds/dL', sp.expand(VB['N']['C2^2'] - 2 * sp.diff(sN2, L)) == 0)
    # Larin-Vermaseren hep-ph/9302208 gamma_1 (vertex Z_1), xi_LV = 1 - xi
    xl = 1 - X
    g1 = {'C2': X, 'CA': (3 + X) / 4}           # one loop gamma_1 = C_F(1 - xi_LV) + C_A(1 - xi_LV/4)
    g12 = {'C2^2': R(-3, 2), 'C2CA': R(17, 2) - R(5, 2) * xl + xl ** 2 / 4, 'CA^2': R(67, 24) - R(15, 16) * xl + xl ** 2 / 8}
    for c in cols:
        check('NDR vertex single pole %s = gamma_1^(2)/2 (Larin-Vermaseren)' % c, sp.expand(pc(VA['N'][c], 1) - g12[c] / 2) == 0)
    # double poles from the RG: Z = 1 + a z11/eps + ...; colour algebra with symbols
    C2, CA = sp.symbols('C2 CA')
    z11 = -(C2 * X + CA * (3 + X) / 4)
    zz = sp.expand(rg_double(z11, R(11, 3) * CA, CA * (-R(13, 6) + X / 2)))
    pred = {'C2^2': -zz.coeff(C2, 2), 'C2CA': -zz.coeff(C2, 1).coeff(CA, 1), 'CA^2': -zz.coeff(CA, 2)}
    for c in cols:
        check('NDR vertex double pole %s = RG prediction %s' % (c, sp.factor(pred[c])), sp.expand(pc(VA['N'][c], 2) - pred[c]) == 0)
    print('=== BMHV tests (KS 2504.06080 eq. (4.10), two-loop singular counterterms, SU(2), xi = 1)')
    ks = {'C2^2': -R(1, 2) / E ** 2 - R(17, 12) / E, 'C2CA': (-4 / E ** 2 + R(20, 9) / E) / 2, 'CA^2': (-R(17, 2) / E ** 2 + R(67, 12) / E) / 4}
    for c in cols:
        bp = sp.expand(poles(VA['B'][c]).subs(X, 1))
        check('BMHV vertex poles %s at xi=1 = KS: %s' % (c, ks[c]), sp.expand(bp - ks[c]) == 0)
    # ---------------------------------------------------------------- remainders
    print('=== remainders after conversion')
    fA1 = {c: fin(vA['N'][c]) for c in ('C2', 'CA')}
    fB1 = {c: fin(vB['N'][c]) for c in ('C2', 'CA')}
    fS1 = fin(sN)
    comp = {'C2^2': (z1 * fA1['C2'], z1 * fB1['C2'], z1 * fS1), 'C2CA': (z1 * fA1['CA'], z1 * fB1['CA'], 0), 'CA^2': (0, 0, 0)}
    half = {'C2^2': z1 ** 2 / 2, 'C2CA': 0, 'CA^2': 0}
    DV, DS = {}, {}
    for c in cols:
        rA = sp.expand(VA['B'][c] - VA['N'][c] - comp[c][0])
        rB = sp.expand(VB['B'][c] - VB['N'][c] - comp[c][1])
        rS = sp.expand(SE['B'][c] - SE['N'][c] - comp[c][2])
        check('%s: vertex A remainder free of L, zeta3, pi^2' % c, nolog(rA))
        check('%s: vertex B (p^mu pslash) remainder = 0' % c, rB == 0)
        check('%s: self-energy remainder free of L, zeta3, pi^2' % c, nolog(rS))
        DV[c] = sp.factor(fin(rA) - half[c])
        DS[c] = sp.factor(fin(rS) - half[c])
        print('  %-5s Delta_psiGpsi = %s ; Delta_psipsi = %s ; pole of B-N: vertex %s, SE %s'
              % (c, DV[c], DS[c], sp.factor(poles(rA)), sp.factor(poles(rS))))
    check('Delta_psipsi C2^2 = -(121xi^2-412xi+5651)/2880 (trackL_twoloop_conv.tex)', sp.expand(DS['C2^2'] + (121 * X ** 2 - 412 * X + 5651) / R(2880)) == 0)
    check('Delta_psipsi C2CA = (66229+12762xi-591xi^2)/17280 (trackL_twoloop_conv.tex)', sp.expand(DS['C2CA'] - (66229 + 12762 * X - 591 * X ** 2) / R(17280)) == 0)
    print('=== kinetic finite counterterm K = Delta_psipsi - Delta_psiGpsi + (z_g + z_G/2)  [z_g + z_G/2 = 0 for these colours]')
    K = {c: sp.factor(sp.expand(DS[c] - DV[c])) for c in cols}
    Lval = {'C2^2': R(127, 36), 'C2CA': R(-1181, 216), 'CA^2': R(31, 24)}
    for c in cols:
        print('  K[%s] = %s ;  xi=1: %s ; xi=0: %s ;  L (2610.38618) K_R at xi=1: %s' % (c, K[c], K[c].subs(X, 1), K[c].subs(X, 0), Lval[c]))
        check('K[%s](1) = L/KS value %s' % (c, Lval[c]), sp.expand(K[c].subs(X, 1) - Lval[c]) == 0)
    st = (3 * X ** 2 + 519 * X + 4558) / R(1440)
    check('K[C2^2](xi) = 2312.11291 abelian Y^4 coefficient (3xi^2+519xi+4558)/1440 at all xi', sp.expand(K['C2^2'] - st) == 0)
    # ---------------------------------------------------------------- Rbar c psi
    print('=== Rbar c psi')
    rN, rB = rc['N'], rc['B']
    o1N, o1B = rN['one'].get('CA', 0), sp.expand(rB['one'].get('CA', 0) - X / 4)   # + BM finite -xi C_A/4
    print('  one loop NDR', sp.factor(o1N), ' BMHV', sp.factor(o1B))
    check('NDR one-loop pole = +xi C_A/2 (BM: -xi C_A/2 S_Rcpsi)', sp.expand(pc(o1N, 1) - X / 2) == 0)
    check('one-loop BMHV - NDR (incl. finite -xi C_A/4) = 0', sp.expand(o1B - o1N) == 0)
    check('one loop proportional to xi (k_c = 0)', sp.expand(o1N.subs(X, 0)) == 0)
    rcols = ('C2CA', 'CA^2')
    T2 = {s: {c: rc[s]['two'].get(c, 0) for c in cols} for s in 'NB'}
    for s in 'NB':
        for c in cols:
            print('  %s two loops %-5s %s' % (s, c, sp.collect(T2[s][c], [E, L], sp.factor)))
        print('  %s two loops CAS2  %s' % (s, sp.collect(rc[s]['CAS2'], [E, L], sp.factor)))
    check('no C2^2 in Rbar c psi', T2['N']['C2^2'] == 0 and T2['B']['C2^2'] == 0)
    # NDR: Z_Rcpsi = Ztilde_1 (ghost-gluon vertex constant): Chetyrkin hep-ph/0405193 (gamma_1^ccg)_1 = CA^2 (5xi/8 + xi^2/8)
    check('NDR C2CA two-loop: no pole (Ztilde_1 has no C_F at two loops)', poles(T2['N']['C2CA']) == 0)
    check('NDR CA^2 single pole = (5xi+xi^2)/16 (Chetyrkin (gamma_1^ccg)_1/2)', sp.expand(pc(T2['N']['CA^2'], 1) - (5 * X + X ** 2) / 16) == 0)
    zR = -X * CA / 2
    zzR = sp.expand(rg_double(zR, R(11, 3) * CA, CA * (-R(13, 6) + X / 2)))
    check('NDR CA^2 double pole = RG prediction %s' % sp.factor(-zzR.coeff(CA, 2)), sp.expand(pc(T2['N']['CA^2'], 2) + zzR.coeff(CA, 2)) == 0)
    check('NDR CAS2: no pole (Ztilde_1 has no n_f at two loops)', poles(rN['CAS2']) == 0)
    check('two loops proportional to xi (k_c = 0) in both schemes',
          all(sp.expand(T2[s][c].subs(X, 0)) == 0 for s in 'NB' for c in rcols) and all(sp.expand(rc[s]['CAS2'].subs(X, 0)) == 0 for s in 'NB'))
    ksR = {'CA^2': -R(5, 2) / E ** 2 / 4, 'C2CA': -R(1, 3) / E / 2, 'CAS2': R(1, 9) / E / 2}
    for c in rcols:
        check('BMHV Rbar c psi poles %s at xi=1 = KS (4.6): %s' % (c, ksR[c]), sp.expand(poles(T2['B'][c]).subs(X, 1) - ksR[c]) == 0)
    check('BMHV Rbar c psi poles CAS2 at xi=1 = KS: %s' % ksR['CAS2'], sp.expand(poles(rB['CAS2']).subs(X, 1) - ksR['CAS2']) == 0)
    DR = {}
    for c in rcols:
        r = sp.expand(T2['B'][c] - T2['N'][c])
        check('Rbar c psi %s remainder free of L, zeta3, pi^2' % c, nolog(r))
        DR[c] = sp.factor(fin(r))
    F1 = fin(o1N)
    compS2 = sp.expand(-R(5, 6) * F1 + R(5, 6) * X * sp.diff(F1, X))
    r = sp.expand(rB['CAS2'] - rN['CAS2'] - compS2)
    check('Rbar c psi CAS2 remainder free of L, zeta3, pi^2 (composition %s)' % compS2, nolog(r))
    DR['CAS2'] = sp.factor(fin(r))
    s_cGc = {'C2CA': 0, 'CA^2': 0, 'CAS2': X * (81 - 41 * X) / R(1152)}      # z_g + z_c/2 = Delta_cbarGc (zeta form)
    dz = -5 * X ** 2 / R(108)                                                  # Delta_zetacc (Track L3)
    BL = {}
    Lb = {'C2CA': R(1, 36), 'CA^2': R(1, 24), 'CAS2': R(-35, 432)}
    print('  remainders and the needed Rbar counterterm B = Delta_Rcpsi - (z_g + z_c/2)  [L: -int Rbar B s_d psi]')
    for c in ('C2CA', 'CA^2', 'CAS2'):
        BL[c] = sp.factor(sp.expand(DR[c] - s_cGc[c]))
        print('  %-5s Delta_Rcpsi = %s ;  B = %s ; xi=1: %s (L B_R: %s)' % (c, DR[c], BL[c], BL[c].subs(X, 1), Lb[c]))
        check('B[%s](1) = L/KS %s' % (c, Lb[c]), sp.expand(BL[c].subs(X, 1) - Lb[c]) == 0)
    print('  CAS2: Delta_Rcpsi - Delta_zetacc =', sp.factor(sp.expand(DR['CAS2'] - dz)), ';  B[CAS2] + kappa =',
          sp.factor(sp.expand(BL['CAS2'] + X * (37 * X + 243) / R(3456))))
    print('  K + B (= K + B + n_cbarc with n_cbarc = 0, convention independent; K - B is not):',
          {c: sp.factor(sp.expand(K[c] + BL[c])) for c in ('CA^2', 'C2CA')})
    print('=== summary: %d checks, %d failed' % (len(OK), sum(1 for _, o in OK if not o)))
    for l, o in OK:
        if not o:
            print('   FAILED:', l)
    return K, BL


if __name__ == '__main__':
    main()
