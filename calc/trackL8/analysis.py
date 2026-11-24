"""Track L8 (GG3) analysis.  Reads res_<func><scheme><cls>.pkl written by run.py.

Conventions (Minkowski FORM metric, units p^2 = -1, ratios to the tree, units a^2 x colour):
  GG:  X^{mu nu} = sum of diagrams = i Pi^{mu nu};  tree i(-p^2 g + p p).  At phat = 0
       Pi = T (-p^2 gbar + pbar pbar) + N pbar pbar   (Track L definition; T = alpha1, T + N = alpha2).
       BMHV with p = pbar + phat, local monomial basis to O(phat^2):
       Pi = -(a1 pbar^2 + a3 phat^2) gbar - (a4 pbar^2 + a5 phat^2) ghat + a2 pbar pbar + a6 phat phat
            + a7 (pbar phat + phat pbar)
       KS 2504.06080 monomials (L_ct = -a^2 Y M): M1 = Gbar boxbar Gbar, M2 = Gbar dbar dbar Gbar, M3 = Gbar boxhat Gbar,
       M4 = Ghat boxbar Ghat, M5 = Ghat boxhat Ghat, M6 = Ghat dhat dhat Ghat, M7 = Gbar dbar dhat Ghat; the poles of the
       function equal (a1, a2, a3, a4, a5, a6, a7) = (2Y1, -2Y2, 2Y3, 2Y4, 2Y5, -2Y6, -Y7), and KS's "S2" with C_A = 2
       means C_A S2 / 2 (so a = KS's printed number for the C_A S2 entries except a7 = -Y7/2).
  GGG: X^{mu nu rho} f^{abc} at (p,-p,0) = A g^{mu nu} p^rho + B1 g^{mu rho} p^nu + B2 g^{nu rho} p^mu + C p p p / p^2;
       tree (Peskin) A = 2, B1 = B2 = -1; ratios F_A = A/2, F_B1 = -B1, F_B2 = -B2, F_C = C.
       KS's monomial (dGtilde G) G = f (d^mu G^{a nu}) G^{b nu} G^{c mu} is the tree cubic term / g, so
       L_ct = -a^2 Y g (dGtilde G) G = -Y x tree:  function pole = +Y (C_A S2 entries: KS number / 2).
Conversion (exponential form, Track L3): Delta_F = [F_B - F_N - (2 z_g1 + z_xi1 xi d_xi + l1) F_N1]_fin - l1^2/2 F_tree,
  z_g1 = -5/12 S2, z_xi1 = z_G1 = 5/6 S2; l1 = z_G1 (GG_T), z_g1 + 3/2 z_G1 (GGG), both = 5/6 S2, so 2 z_g1 + l1 = 0.
"""
import os, sys, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, xi, L, C2, CA, S2, z2, z3, lam, eta = sp.symbols('ep xi L C2 CA S2 z2 z3 lam eta')
R = sp.Rational
OK = []
COL = {'C2S2': C2 * S2, 'CAS2': CA * S2}


def check(label, cond):
    OK.append(bool(cond))
    print('  [%s] %s' % ('PASS' if cond else 'FAIL', label))


def load(tag):
    return pickle.load(open(os.path.join(HERE, 'res_%s.pkl' % tag), 'rb'))


def cc(x, mon):
    x = sp.expand(x)
    if x == 0:
        return sp.Integer(0)
    pw = sp.Poly(mon, C2, CA, S2).monoms()[0]
    out = 0
    for t in sp.Add.make_args(x):
        if sp.Poly(t, C2, CA, S2).monoms()[0] == pw:
            out += t / mon
    return sp.expand(out)


def lt(x, n):
    """truncate Laurent series in ep at ep^n"""
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] <= n))


def epc(x, n):
    return sp.expand(sp.expand(x).coeff(ep, n))


def pole(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] < 0))


def fin(x):
    return epc(x, 0)


def lc(x, k):
    return sp.expand(sp.expand(x).coeff(lam, k))


def show(x):
    return sp.collect(sp.expand(x), [ep, L], sp.factor)


def ser(expr, n=4):
    """series of a rational function of ep around 0 to ep^n"""
    return sp.expand(sp.series(expr, ep, 0, n + 1).removeO())


# ------------------------------------------------------------------ decompositions
def gg_ndr(v, nmax):
    """v: {'Pgb': g.X, 'Pbb': p.X.p} (d-dim).  returns Pi coefficients (pi_g, pi_pp) = X/i"""
    d = 4 - 2 * ep
    inv = ser(1 / (d - 1), 6)
    cg = lt(sp.expand((v['Pgb'] + v['Pbb']) * inv), nmax)
    cpp = lt(sp.expand(v['Pbb'] + cg), nmax)
    return dict(T=sp.expand(cg / sp.I), A2=sp.expand(cpp / sp.I))


def gg_bmhv(v, nmax):
    """BMHV projections (polynomials in lam to lam^4).  Returns the alpha coefficients and locality probes."""
    out = {}
    pb2 = -(1 - lam ** 2)
    ph2 = -lam ** 2
    Pgb, Pbb, Pgh, Phh, Pbh, Phb = (sp.expand(v[k]) for k in ('Pgb', 'Pbb', 'Pgh', 'Phh', 'Pbh', 'Phb'))

    def eta_series(x, kmax):
        return sp.expand(sp.series(x, lam, 0, 2 * kmax + 1).removeO())
    # c_gb = (Pgb - Pbb/pb2)/3 ; c_bb = (Pbb - pb2 c_gb)/pb2^2
    cgb = eta_series((Pgb - Pbb / pb2) / 3, 2)
    cbb = eta_series((Pbb - pb2 * cgb) / pb2 ** 2, 1)
    # Phh = ph2 (c_gh + ph2 c_hh);  Pgh = (d-4) c_gh + ph2 c_hh
    d = 4 - 2 * ep
    q = sp.expand(sp.cancel(Phh / ph2))                    # = c_gh + ph2 c_hh   (Phh = O(lam^2))
    q = sp.expand(sum(lc(q, k) * lam ** k for k in range(0, 3)))        # known to O(eta)
    inv = ser(1 / (d - 5), 6)
    cgh = lt(sp.expand((Pgh - q) * inv), nmax)
    cgh = sp.expand(sum(lc(cgh, k) * lam ** k for k in range(0, 3)))
    r = lt(sp.expand(q - cgh), nmax)                      # = ph2 c_hh = -lam^2 c_hh
    chh0 = sp.expand(-lc(r, 2))
    # consistency at eta^0: Pgh0 = (d-4) c_gh0  and  Phh/ph2 |_0 = c_gh0 (the hat-hat machinery)
    out['hatcons'] = sp.expand(lt(lc(Pgh, 0) - (d - 4) * lc(q, 0), nmax))
    out['hatcons_r0'] = sp.expand(lc(r, 0))
    cbh0 = sp.expand(lc(Pbh, 2) / (-1) * (-1))           # Pbh = pb2 ph2 c_bh = (1-eta) eta c_bh
    cbh0 = sp.expand(lc(Pbh, 2))
    chb0 = sp.expand(lc(Phb, 2))
    I = sp.I
    pgb = [sp.expand(lc(cgb, 2 * k) / I) for k in range(3)]
    pbb = [sp.expand(lc(cbb, 2 * k) / I) for k in range(2)]
    pgh = [sp.expand(lc(cgh, 2 * k) / I) for k in range(2)]
    out.update(a1=pgb[0], a3=sp.expand(pgb[0] + pgb[1]), a2=pbb[0], a4=pgh[0], a5=sp.expand(pgh[0] + pgh[1]),
               a6=sp.expand(chh0 / I), a7=sp.expand(cbh0 / I), a7b=sp.expand(chb0 / I),
               nl_bb1=pbb[1], nl_gb2=pgb[2])
    return out


def ggg(v, scheme, nmax):
    D = 4 if scheme == 'B' else 4 - 2 * ep
    Am, B1, B2, Cc = sp.symbols('Am B1 B2 Cc')
    p2 = -1
    eqs = [sp.Eq(v['Q1'], p2 * (D * Am + B1 + B2 + Cc)), sp.Eq(v['Q2'], p2 * (Am + D * B1 + B2 + Cc)),
           sp.Eq(v['Q3'], p2 * (Am + B1 + D * B2 + Cc)), sp.Eq(v['Q4'], p2 ** 2 * (Am + B1 + B2 + Cc))]
    s = sp.solve(eqs, [Am, B1, B2, Cc], dict=True)[0]
    f = lambda x: lt(ser(sp.expand(x), nmax + 2) if scheme == 'N' else sp.expand(x), nmax)
    return dict(FA=f(s[Am] / 2), FB1=f(-s[B1]), FB2=f(-s[B2]), FC=f(s[Cc]))


def main():
    print('=== Track L8 (GG3) analysis')
    GN, GB = load('GGNQ'), load('GGBQ')
    GNP, GBP = load('GGNP'), load('GGBP')
    # ---------------------------------------------------------------- GG at eta^0
    one_N = gg_ndr({k: GN['one'][k] + GNP['one'][k] for k in ('Pgb', 'Pbb')}, 2)
    two_N = gg_ndr(GN['two'], 1)
    one_B = gg_bmhv({k: GB['one'][k] + GBP['one'][k] for k in GB['one']}, 2)
    two_B = gg_bmhv(GB['two'], 1)
    print('\n=== (a) GG one loop')
    TN1 = sp.expand(one_N['T'])
    NN1 = sp.expand(one_N['A2'] - one_N['T'])
    check('NDR one-loop GG transverse (N = 0, all colours, O(ep^2))', sp.expand(NN1) == 0)
    print('   NDR one loop T =', show(lt(TN1, 0)))
    TN1r = fin(TN1)            # MSbar renormalized (pole removed), ep -> 0
    # BMHV one loop + BM finite one-loop counterterm (tree level):  Pi_ct = (1/2) gbar + (5/6) pbar pbar at eta^0
    TB1 = sp.expand(one_B['a1'] + R(1, 2) * S2)
    NB1 = sp.expand(one_B['a2'] + R(5, 6) * S2 - TB1)
    check('one-loop BMHV(+BM fct) - NDR: T = 5/6 S2 (z_G1)', sp.expand(fin(TB1) - TN1r) == R(5, 6) * S2)
    check('one-loop BMHV(+BM fct): N = 0 (Slavnov-Taylor at one loop)', fin(NB1) == 0)
    check('one-loop BMHV loop alone N = -1/3 S2 (trackL)', fin(sp.expand(one_B['a2'] - one_B['a1'])) == -R(1, 3) * S2)
    check('one-loop BMHV pole = NDR pole (4-dim part) for T', sp.expand(pole(one_B['a1']) - pole(TN1)) == 0)
    print('   one-loop BMHV evanescent poles: a3 =', show(pole(one_B['a3'])), ' a4 =', show(pole(one_B['a4'])),
          ' a5 =', show(pole(one_B['a5'])), ' a6 =', show(pole(one_B['a6'])), ' a7 =', show(pole(one_B['a7'])))
    oQ = gg_bmhv(GB['one'], 2)
    check('one-loop S2 (fermion bubble): evanescent pole only in gbar phat^2, = +1/(3ep) (cancelled by BM (S2/3ep) Gbar dhat^2 Gbar)',
          all(pole(oQ[k]) == 0 for k in ('a4', 'a5', 'a6', 'a7')) and sp.expand(pole(oQ['a3']) - S2 / (3 * ep)) == 0)
    oP = gg_bmhv(GBP['one'], 2)
    check('one-loop pure YM in BMHV is O(d) covariant: a3 = a4 = a5 = a1, a6 = a7 = a2 (through ep^1)',
          all(lt(oP[k] - oP['a1'], 1) == 0 for k in ('a3', 'a4', 'a5')) and all(lt(oP[k] - oP['a2'], 1) == 0 for k in ('a6', 'a7')))
    # ---------------------------------------------------------------- GG two loops, eta^0
    print('\n=== (b) GG two loops, eta^0: T, N, remainders (units a^2)')
    TN2 = sp.expand(two_N['T'])
    NN2 = sp.expand(two_N['A2'] - two_N['T'])
    check('NDR two-loop GG transverse: N = 0 (C2S2, CAS2, all xi, incl. poles, L)', lt(NN2, 0) == 0)
    TB2 = sp.expand(two_B['a1'])
    NB2 = sp.expand(two_B['a2'] - two_B['a1'])
    res = {}
    for cn, mon in COL.items():
        tn, tb, nb = cc(TN2, mon), cc(TB2, mon), cc(NB2, mon)
        print('  %s NDR T: poles %s | fin %s' % (cn, show(pole(tn)), show(fin(tn))))
        print('  %s BMHV T: poles %s' % (cn, show(pole(tb))))
        print('  %s BMHV N: poles %s | fin %s' % (cn, show(pole(nb)), show(fin(nb))))
        comp = sp.expand(R(5, 6) * xi * sp.diff(cc(TN1r * S2, mon), xi))
        dT = sp.expand(fin(tb) - fin(tn) - comp)
        res[cn] = dict(T=dT, N=fin(nb), Tpole=pole(tb), Npole=pole(nb), TpoleN=pole(tn))
        print('  %s Delta_T = %s ;  N_fin = %s' % (cn, show(dT), show(fin(nb))))
        check('%s Delta_T local (no L, z3, z2)' % cn, not dT.has(L) and not dT.has(z3) and not dT.has(z2))
    L2T = (L ** 2 * (2 * xi + 3) / 6 + L * (12 * xi ** 2 - 23 * xi - 150) / 36 + (-870 * xi ** 2 - 503 * xi + 3456 * z3 + 7119) / R(864)
           + (3 * xi ** 2 - xi + 90) / (72 * ep) - (2 * xi + 3) / (6 * ep ** 2))
    L2N = -(67 * xi + 73) / R(1080) + (4 * xi + 13) / (36 * ep)
    check('C_A S2 BMHV T and N full functions (poles, L^2, L, z3, all xi) = calc/trackL2/twoloop.out (independent engine)',
          sp.expand(lt(cc(TB2, COL['CAS2']), 0) - L2T) == 0 and sp.expand(lt(cc(NB2, COL['CAS2']), 0) - L2N) == 0)
    check('C_A S2: Delta_T = (747+337xi-30xi^2)/864 (E12, longitudinal z_G)',
          sp.expand(res['CAS2']['T'] - (747 + 337 * xi - 30 * xi ** 2) / R(864)) == 0)
    check('C_A S2: N_fin = -(73+67xi)/1080 (E10)', sp.expand(res['CAS2']['N'] + (73 + 67 * xi) / R(1080)) == 0)
    check('C2 S2: Delta_T = (245-167xi)/432 (E12)', sp.expand(res['C2S2']['T'] - (245 - 167 * xi) / R(432)) == 0)
    check('C2 S2: N_fin = (17+5xi)/48 (E10)', sp.expand(res['C2S2']['N'] - (17 + 5 * xi) / R(48)) == 0)
    check('C_A S2 BMHV T poles at xi=1 = KS (-5/(6ep^2) + 23/(18ep))',
          sp.expand(res['CAS2']['Tpole'].subs(xi, 1) - (-R(5, 6) / ep ** 2 + R(23, 18) / ep)) == 0)
    check('C_A S2 BMHV N pole at xi=1 = 17/(36ep) (KS, E8)', sp.expand(res['CAS2']['Npole'].subs(xi, 1) - R(17, 36) / ep) == 0)
    check('C2 S2 BMHV T pole = 2(2+xi)/(9ep) (E13, = KS 2/(3ep) at xi=1)', sp.expand(res['C2S2']['Tpole'] - 2 * (2 + xi) / (9 * ep)) == 0)
    print('  C2S2 N pole (general xi):', show(res['C2S2']['Npole']), ';  C_A S2 N pole:', show(res['CAS2']['Npole']))
    pickle.dump(res, open(os.path.join(HERE, 'gg_eta0.pkl'), 'wb'))
    # ---------------------------------------------------------------- GG evanescent
    print('\n=== (c) GG at phat != 0: two-loop BMHV poles (= -singular counterterms) and finite parts')
    print('  machinery checks: Pgh0 - (d-4) (Phh/phat^2)_0 =', show(two_B['hatcons']), ';  r0 =', show(two_B['hatcons_r0']))
    check('hat-hat consistency Pgh0 = (d-4) c_gh0 (poles and finite part, two loops)', lt(two_B['hatcons'], 0) == 0)
    check('hat-hat consistency one loop', lt(one_B['hatcons'], 1) == 0)
    check('p-pbar symmetry a7 = a7b (two loops)', lt(sp.expand(two_B['a7'] - two_B['a7b']), 0) == 0)
    for cn, mon in COL.items():
        for k in ('nl_bb1', 'nl_gb2'):
            check('%s non-local %s pole-free' % (cn, k), pole(cc(two_B[k], mon)) == 0)
    KS = {('CAS2', 'a3'): -R(7, 8) / ep ** 2 + R(43, 288) / ep, ('CAS2', 'a4'): -R(13, 18) / ep ** 2 + R(103, 54) / ep,
          ('CAS2', 'a5'): R(11, 36) / ep ** 2 - R(317, 432) / ep, ('CAS2', 'a6'): R(1, 3) / ep ** 2 - R(13, 18) / ep,
          ('CAS2', 'a7'): -(R(5, 4) / ep ** 2 - R(371, 144) / ep) / 2,
          ('C2S2', 'a3'): 2 * (R(1, 12) / ep ** 2 - R(17, 144) / ep), ('C2S2', 'a4'): 0, ('C2S2', 'a5'): 0,
          ('C2S2', 'a6'): 0, ('C2S2', 'a7'): 0}
    ev = {}
    names = dict(a3='Gbar boxhat Gbar (gbar phat^2)', a4='Ghat boxbar Ghat (ghat pbar^2)', a5='Ghat boxhat Ghat (ghat phat^2)',
                 a6='Ghat dhat dhat Ghat (phat phat)', a7='Gbar dbar dhat Ghat (pbar phat + phat pbar)')
    for cn, mon in COL.items():
        for k in ('a3', 'a4', 'a5', 'a6', 'a7'):
            x = cc(two_B[k], mon)
            pl, fn = pole(x), fin(x)
            ev[(cn, k)] = (pl, fn)
            print('  %s %s [%s]: poles %s | finite %s' % (cn, k, names[k], show(pl), show(fn)))
            check('%s %s poles local (no L)' % (cn, k), not pl.has(L))
            check('%s %s poles at xi=1 = KS 2504.06080 (4.2)' % (cn, k), sp.expand(pl.subs(xi, 1) - KS[(cn, k)]) == 0)
    pickle.dump(ev, open(os.path.join(HERE, 'gg_evan.pkl'), 'wb'))
    # ---------------------------------------------------------------- GGG
    print('\n=== (d) GGG at (p,-p,0), phat = 0')
    VN, VB = load('GGGNQ'), load('GGGBQ')
    VNP, VBP = load('GGGNP'), load('GGGBP')
    o1N = ggg({k: VN['one'][k] + VNP['one'][k] for k in VN['one']}, 'N', 1)
    o1B = ggg({k: VB['one'][k] + VBP['one'][k] for k in VB['one']}, 'B', 1)
    t2N = ggg(VN['two'], 'N', 0)
    t2B = ggg(VB['two'], 'B', 0)
    print('  NDR one loop:', {k: show(lt(v, 0)) for k, v in o1N.items()})
    for k in ('FA', 'FB1', 'FB2', 'FC'):
        tr = 0 if k == 'FC' else 1
        dB = sp.expand(fin(o1B[k]) + R(1, 6) * S2 * tr - fin(o1N[k]))
        # (for FC the tree is 0, so this checks that the one-loop FC remainder vanishes)
        check('one loop GGG BMHV(+BM 1/6 S2 fct) - NDR, %s = 5/6 S2 x tree (E9)' % k, dB == R(5, 6) * S2 * tr)
    check('one loop GGG Bose symmetry FB1 = FB2 (both schemes)', lt(o1N['FB1'] - o1N['FB2'], 0) == 0 and
          lt(o1B['FB1'] - o1B['FB2'], 0) == 0)
    o1Nr = {k: fin(v) for k, v in o1N.items()}
    dres = {}
    for cn, mon in COL.items():
        D = {}
        for k in ('FA', 'FB1', 'FB2', 'FC'):
            tb, tn = cc(t2B[k], mon), cc(t2N[k], mon)
            comp = sp.expand(R(5, 6) * xi * sp.diff(cc(o1Nr[k] * S2, mon), xi))
            D[k] = sp.expand(fin(tb) - fin(tn) - comp)
            print('  %s %s: NDR poles %s | BMHV poles %s | Delta %s' % (cn, k, show(pole(tn)), show(pole(tb)), show(D[k])))
        check('%s GGG remainder local: no L, z3; FC = 0; FA = FB1 = FB2 (single tree structure)' % cn,
              not any(D[k].has(L) or D[k].has(z3) for k in D) and D['FC'] == 0 and
              sp.expand(D['FA'] - D['FB1']) == 0 and sp.expand(D['FA'] - D['FB2']) == 0)
        pb = {k: pole(cc(t2B[k], mon)) for k in ('FA', 'FB1', 'FB2', 'FC')}
        check('%s BMHV GGG poles local (tree structure only, no L)' % cn,
              pb['FC'] == 0 and sp.expand(pb['FA'] - pb['FB1']) == 0 and not pb['FA'].has(L))
        dres[cn] = dict(Delta=D['FA'], pole=pb['FA'], ndrpole=pole(cc(t2N['FA'], mon)))
    # NDR Z-factor identity Z_1 Ztilde_3 = Z_3 Ztilde_1 (S2 colours at a^2), delta = Z - 1 = -pole(subrenormalized function)
    GhN = load('GNS')
    gh2 = sp.expand(GhN['two']['P1'])
    for cn, mon in COL.items():
        lhs = -dres[cn]['ndrpole'] - pole(cc(gh2, mon))
        rhs = -res[cn]['TpoleN']
        if cn == 'CAS2':
            lhs += -R(2, 3) * (R(3, 4) - xi / 4) / ep ** 2
            rhs += xi / 3 / ep ** 2
        print('  %s NDR: delta_1(3g) = %s, delta_c(ghost) = %s, delta_3 = %s' % (cn, show(-dres[cn]['ndrpole']), show(-pole(cc(gh2, mon))), show(rhs)))
        check('%s NDR Z_1 Ztilde_3 = Z_3 Ztilde_1 at two loops (input: Ztilde_1^(2)[S2] = 0, trackL3)' % cn, sp.expand(lhs - rhs) == 0)
        ndp = {k: pole(cc(t2N[k], mon)) for k in ('FA', 'FB1', 'FB2', 'FC')}
        check('%s NDR GGG poles local: tree structure only' % cn, ndp['FC'] == 0 and sp.expand(ndp['FA'] - ndp['FB1']) == 0
              and sp.expand(ndp['FA'] - ndp['FB2']) == 0 and not ndp['FA'].has(L))
    check('C2 S2 BMHV GGG pole at xi=1 = KS (1/(3ep))', sp.expand(dres['C2S2']['pole'].subs(xi, 1) - R(1, 3) / ep) == 0)
    check('C_A S2 BMHV GGG poles at xi=1 = KS (-5/(4ep^2) + 67/(288ep))',
          sp.expand(dres['CAS2']['pole'].subs(xi, 1) - (-R(5, 4) / ep ** 2 + R(67, 288) / ep)) == 0)
    # finite non-invariant counterterm
    print('\n=== (e) finite GGG counterterm n_3 (Lagrangian a^2 n_3 x tree cubic, barred)')
    zgG = {'CAS2': -(60 * xi ** 2 - 243 * xi + 1775) / R(3456), 'C2S2': sp.Integer(0)}    # z_g + z_G/2 (E12, ghost sector)
    nres = {}
    for cn in COL:
        zG_long = res[cn]['T']
        n3l = sp.factor(sp.expand(zgG[cn] + zG_long - dres[cn]['Delta']))
        n3ks = sp.factor(sp.expand(n3l + res[cn]['N']))
        nres[cn] = dict(long=n3l, KS=n3ks)
        print('  %s Delta_GGG = %s' % (cn, sp.factor(dres[cn]['Delta'])))
        print('  %s n_3 (longitudinal GG convention) = %s   [xi=1: %s]' % (cn, n3l, n3l.subs(xi, 1)))
        print('  %s n_3 (KS convention, Gbar boxbar Gbar only)  = %s   [xi=1: %s]' % (cn, n3ks, n3ks.subs(xi, 1)))
        print('  %s BMHV GGG poles: %s' % (cn, show(dres[cn]['pole'])))
    check('KS 2504.06080 (4.19) at xi=1: C2 S2 finite GGG = 23/72', sp.expand(nres['C2S2']['KS'].subs(xi, 1) - R(23, 72)) == 0)
    check('KS 2504.06080 (4.19) at xi=1: C_A S2 finite GGG = 365/3456 (= 365/1728 S2 at C_A = 2)',
          sp.expand(nres['CAS2']['KS'].subs(xi, 1) - R(365, 3456)) == 0)
    pickle.dump(dict(dres=dres, nres=nres), open(os.path.join(HERE, 'ggg.pkl'), 'wb'))
    # ---------------------------------------------------------------- direct ST test in C2 S2 (referee refL8)
    # In the C2 S2 colour the ghost dressing functions have no two-loop part and no product of one-loop
    # functions carries C2 S2, so p_mu Gamma^{mu nu rho}(p,-p,0) = Slavnov-Taylor is linear in the two-loop
    # functions (ratio-to-tree units): F_B2 = T and 2 F_A - F_B1 + F_C = T + N.  This fixes n_3 without the
    # E12 ghost input and without the conversion formula.
    print('\n=== (f) direct Slavnov-Taylor test, C2 S2 colour (no E12 input, no conversion formula)')
    m = COL['C2S2']
    TNc, NNc = cc(TN2, m), cc(NN2, m)
    TBc, NBc = cc(TB2, m), cc(NB2, m)
    gNc = {k: cc(t2N[k], m) for k in ('FA', 'FB1', 'FB2', 'FC')}
    gBc = {k: cc(t2B[k], m) for k in ('FA', 'FB1', 'FB2', 'FC')}
    r1N = sp.expand(lt(TNc - gNc['FB2'], 0))
    r2N = sp.expand(lt(TNc + NNc - 2 * gNc['FA'] + gNc['FB1'] - gNc['FC'], 0))
    check('NDR C2S2: F_B2 = T and 2F_A - F_B1 + F_C = T + N exactly (poles, L, z3, all xi)', r1N == 0 and r2N == 0)
    r1B = sp.expand(fin(TBc - gBc['FB2']))
    r2B = sp.expand(fin(TBc + NBc - 2 * gBc['FA'] + gBc['FB1'] - gBc['FC']))
    print('  BMHV: [T - F_B2]_fin = %s ;  [T + N - (2F_A - F_B1 + F_C)]_fin = %s' % (sp.factor(r1B), sp.factor(r2B)))
    check('BMHV C2S2: [T - F_B2]_fin = n_3^long (direct, = value from the conversion formula)',
          sp.expand(r1B - nres['C2S2']['long']) == 0)
    check('BMHV C2S2: [T + N - (2F_A - F_B1 + F_C)]_fin = n_3^long + N_fin = n_3^KS (second component, same n_3)',
          sp.expand(r2B - nres['C2S2']['KS']) == 0)
    print('\n%d checks, %d pass, %d FAIL' % (len(OK), sum(OK), len(OK) - sum(OK)))


if __name__ == '__main__':
    main()
