"""Track L9 (GG4) analysis.  Reads res_<func>BQ.pkl written by run.py (BMHV, S2 colours, two loops = two-loop graphs
plus one-loop graphs with one one-loop counterterm; poles = minus the two-loop singular counterterms).

Conventions: FORM Minkowski metric, p^2 = -1 (pbar^2 = -(1-eta), phat^2 = -eta, eta = lam^2), traces gbar = 4,
ghat = m = d-4 = -2 ep.  Functions are ratios to the tree in the normalisation of the vertex factors (Peskin rules).

rho G c, rho^alpha(p) G^nu c (alpha = rhoext, nu = muext), tree -f g^{alpha nu}:
    Gamma = cb gbar + ch ghat + dbb pbar pbar + dhh phat phat + dbh pbar^alpha phat^nu + dhb phat^alpha pbar^nu
    (d's multiply non-local p p / p^2 structures, p^2 = -1 units); ratios Fb = -cb, Fh = -ch.
cbar G c at cbar(p) G(0) c(p): Gamma^nu = gb pbar^nu + gh phat^nu, tree -f p^nu; identity Gamma_cbarGc = p_alpha Gamma_rho.
GGG at (p,-p,0), d-dim indices: structures A_XY = g_Y(mu nu) v_X(rho), B1_XY = g_Y(mu rho) v_X(nu),
    B2_XY = g_Y(nu rho) v_X(mu), V_abc; the split cubic operator M_XY = f (d_X^mu G^a_Y^nu) G^b_Y^nu G^c_X^mu
    (KS 2504.06080 notation: XY = bh <-> (dbar Gtilde-hat) Ghat Gbar, hb <-> (dhat Gtilde-bar) Gbar Ghat,
    hh <-> (dhat Gtilde-hat) Ghat Ghat, bb <-> the four-dimensional one) has vertex
    V_XY = 2 A_XY - B1_XY - B2_XY at (p,-p,0); the tree is sum_XY V_XY.  Ratios F_A = c_A/2, F_B1 = -c_B1,
    F_B2 = -c_B2; locality: F_A = F_B1 = F_B2 for every XY (one operator per XY), non-local V_abc pole free.
KS dictionary: L_ct = -a^2 g Y M  ->  function pole = +Y;  KS's printed coefficient of sum_R S2 (SU(2), C_A = 2) is
    2 Y per C_A S2 unit.  Same for rho G c and (d cbar) G c (checked on the 4-dim bar parts against Track L3).
"""
import os, sys, pickle, itertools
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, xi, L, C2, CA, S2, z2, z3, z4, lam, eta, m = sp.symbols('ep xi L C2 CA S2 z2 z3 z4 lam eta m')
R = sp.Rational
OK = []
COL = {'C2S2': C2 * S2, 'CAS2': CA * S2}
OUT = {}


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
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] <= n))


def pole(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] < 0))


def fin(x):
    return sp.expand(sp.expand(x).coeff(ep, 0))


def lc(x, k):
    return sp.expand(sp.expand(x).coeff(lam, k))


def ser(expr, n=4):
    return sp.expand(sp.series(expr, ep, 0, n + 1).removeO())


def show(x):
    return sp.collect(sp.expand(x), [ep, L], sp.factor)


# ------------------------------------------------------------------ rank-3 Gram matrix (exact in m, eta)
VSQ = {'b': -(1 - eta), 'h': -eta}
TR = {'b': 4, 'h': m}


def contract(S, T):
    """full contraction of two products of metric/vector factors over the external indices 0,1,2"""
    fac = [('S', f) for f in S] + [('T', f) for f in T]

    def idx(f):
        return f[2:4] if f[0] == 'g' else f[2:3]
    adj = {i: set() for i in range(len(fac))}
    for k in range(3):
        a = [i for i, (s, f) in enumerate(fac) if s == 'S' and k in idx(f)]
        b = [i for i, (s, f) in enumerate(fac) if s == 'T' and k in idx(f)]
        assert len(a) == 1 and len(b) == 1
        adj[a[0]].add(b[0])
        adj[b[0]].add(a[0])
    seen, val = set(), sp.Integer(1)
    for i0 in range(len(fac)):
        if i0 in seen:
            continue
        comp, st = [], [i0]
        seen.add(i0)
        while st:
            x = st.pop()
            comp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    st.append(y)
        types = {fac[i][1][1] for i in comp}
        if len(types) > 1:
            return sp.Integer(0)
        t = types.pop()
        nv = sum(1 for i in comp if fac[i][1][0] == 'v')
        val *= TR[t] if nv == 0 else VSQ[t]
    return sp.expand(val)


def ggg_struct():
    st = {}
    for X in 'bh':
        for Y in 'bh':
            st['A' + X + Y] = (('g', Y, 0, 1), ('v', X, 2))
            st['B1' + X + Y] = (('g', Y, 0, 2), ('v', X, 1))
            st['B2' + X + Y] = (('g', Y, 1, 2), ('v', X, 0))
    for abc in ('bbb', 'bbh', 'bhb', 'hbb', 'hhb', 'hbh', 'bhh', 'hhh'):
        st['V' + abc] = tuple(('v', abc[i], i) for i in range(3))
    return st


def gram_tests():
    print('\n=== (0) Gram matrix of the 20 rank-3 structures (exact): sectors by number of phat')
    st = ggg_struct()
    nh = {k: sum(1 for f in v if f[0] == 'v' and f[1] == 'h') for k, v in st.items()}
    odd = all(contract(st[a], st[b]) == 0 for a in st for b in st if (nh[a] - nh[b]) % 2)
    check('structures with odd and even numbers of phat are orthogonal (hat-space parity)', odd)
    names = list(st)
    G = sp.Matrix([[contract(st[a], st[b]) for b in names] for a in names])
    dt = sp.factor(G.det())
    print('   det Gram =', dt)
    check('Gram matrix non-singular at generic m, eta (20 structures independent)', dt != 0)
    return st


def ggg_decompose(v, nmax):
    """v: projections (keys as gen.GGGE_STRUCT) of one colour, polynomials in lam to lam^2.
    Returns coefficients c_t: n=0 gbar sector to O(eta), the ghat-pbar coefficients at eta^0 (from the n=2 V
    projections, no division by ep) and the n=1 sector at eta^0; plus the machinery check P_Abh(0) = m c(0)."""
    st = ggg_struct()
    out, chk = {}, {}
    # ---- n = 0, gbar sector: exact 4x4 (no m)
    s0 = ['Abb', 'B1bb', 'B2bb', 'Vbbb']
    G0 = sp.Matrix([[contract(st[a], st[b]) for b in s0] for a in s0])
    Pv = sp.Matrix([v[a] for a in s0]).subs(lam, sp.sqrt(eta))
    c0 = G0.inv() * Pv
    for i, a in enumerate(s0):
        x = sp.expand(sp.series(sp.cancel(c0[i]), eta, 0, 2).removeO())
        out[a] = [lt(x.coeff(eta, 0), nmax), lt(x.coeff(eta, 1), nmax)]
    # ---- ghat-pbar coefficients at eta^0 from V_hhb, V_hbh, V_bhh at O(eta) (their coefficient enters at eta^2)
    sh = ['Abh', 'B1bh', 'B2bh']
    sv = ['Vhhb', 'Vhbh', 'Vbhh']
    M = sp.Matrix([[sp.expand(contract(st[a], st[b])).coeff(eta, 1) for b in sh] for a in sv])
    assert all(sp.expand(contract(st[a], st[b])).coeff(eta, 0) == 0 for a in sv for b in sh)
    P1 = sp.Matrix([lc(v[a], 2) for a in sv])
    ch = M.inv() * P1
    for i, a in enumerate(sh):
        out[a] = [lt(ch[i], nmax)]
    # machinery check: P_{A_bh}(eta^0) = sum_t [G]_{eta^0} c_t(0) (m-dependent; through ep^0)
    Gh = sp.Matrix([[sp.expand(contract(st[a], st[b])).coeff(eta, 0) for b in sh] for a in sh])
    lhs = Gh.subs(m, -2 * ep) * ch
    for i, a in enumerate(sh):
        chk[a] = lt(sp.expand(lc(v[a], 0) - lhs[i]), 0)
    # ---- n = 1 sector at eta^0
    s1 = ['Ahb', 'B1hb', 'B2hb', 'Ahh', 'B1hh', 'B2hh', 'Vbbh', 'Vbhb', 'Vhbb']
    M1 = sp.Matrix([[sp.expand(contract(st[a], st[b])).coeff(eta, 1) for b in s1] for a in s1])
    assert all(sp.expand(contract(st[a], st[b])).coeff(eta, 0) == 0 for a in s1 for b in s1)
    Mi = M1.inv().applyfunc(lambda e: ser(sp.cancel(e.subs(m, -2 * ep)), 4))
    P1 = sp.Matrix([lc(v[a], 2) for a in s1])
    c1 = Mi * P1
    for i, a in enumerate(s1):
        out[a] = [lt(c1[i], nmax)]
    return out, chk


def F_of(c, XY, k=0):
    return dict(FA=sp.expand(c['A' + XY][k] / 2), FB1=sp.expand(-c['B1' + XY][k]), FB2=sp.expand(-c['B2' + XY][k]))


# ------------------------------------------------------------------ rho G c (rank 2)
def rgc_decompose(v, nmax):
    d = 4 - 2 * ep
    pb2, ph2 = -(1 - lam ** 2), -lam ** 2
    Pgb, Pbb, Pgh, Phh, Pbh, Phb = (sp.expand(v[k]) for k in ('Pgb', 'Pbb', 'Pgh', 'Phh', 'Pbh', 'Phb'))

    def es(x, kmax):
        return sp.expand(sp.series(x, lam, 0, 2 * kmax + 1).removeO())
    cb = es((Pgb - Pbb / pb2) / 3, 2)
    dbb = es((Pbb - pb2 * cb) / pb2 ** 2, 1)
    q = sp.expand(sp.cancel(Phh / ph2))                     # = ch + ph2 dhh, known to O(eta)
    q = sp.expand(sum(lc(q, k) * lam ** k for k in range(0, 3)))
    ch = lt(sp.expand((Pgh - q) * ser(1 / (d - 5), 6)), nmax)
    ch = sp.expand(sum(lc(ch, k) * lam ** k for k in range(0, 3)))
    r = lt(sp.expand(q - ch), nmax)                         # = ph2 dhh
    out = dict(cb0=lc(cb, 0), cb1=lc(cb, 2), dbb0=lc(dbb, 0), ch0=lc(ch, 0), ch1=lc(ch, 2), dhh0=sp.expand(-lc(r, 2)),
               dbh0=lc(Pbh, 2), dhb0=lc(Phb, 2), hatcons=lt(lc(Pgh, 0) - (d - 4) * lc(q, 0), nmax), r0=lc(r, 0),
               ch0_direct=lt(lc(q, 0), nmax))
    return {k: lt(x, nmax) for k, x in out.items()}


def main():
    print('=== Track L9 (GG4) analysis: two-loop BMHV evanescent singular counterterms, S2 colours, general xi')
    st = gram_tests()
    # =========================================================== rho G c and cbar G c
    print('\n=== (a) rho G c vertex: two kinematics (k1: rho(p) G(0) c(p); k2: rho(p) G(p) c(0))')
    RES = {}
    for tag in ('RGCBQ', 'RGC2BQ'):
        D = load(tag)
        RES[tag] = {cn: rgc_decompose({k: cc(x, mon) for k, x in D['two'].items()}, 0) for cn, mon in COL.items()}
    for tag, kin in (('RGCBQ', 'k1'), ('RGC2BQ', 'k2')):
        for cn in COL:
            o = RES[tag][cn]
            Fb, Fh = -o['cb0'], -o['ch0']
            print('  %s %s: Fb poles %s | fin %s' % (kin, cn, show(pole(Fb)), show(fin(Fb))))
            print('  %s %s: Fh poles %s | fin %s' % (kin, cn, show(pole(Fh)), show(fin(Fh))))
            check('%s %s machinery: Pgh(0) = (d-4) (Phh/phat^2)(0) through ep^0' % (kin, cn), o['hatcons'] == 0)
            check('%s %s machinery: (Phh/phat^2 - ch)(eta^0) = 0' % (kin, cn), o['r0'] == 0)
            check('%s %s poles local: no L in Fb, Fh poles' % (kin, cn), not pole(Fb).has(L) and not pole(Fh).has(L))
            for k in ('cb1', 'ch1', 'dbb0', 'dhh0', 'dbh0', 'dhb0'):
                if pole(o[k]) != 0:
                    print('     non-zero pole in %s: %s' % (k, show(pole(o[k]))))
            check('%s %s locality at O(eta): poles of cb, ch eta-independent; non-local dbb, dhh, dbh, dhb pole free'
                  % (kin, cn), all(pole(o[k]) == 0 for k in ('cb1', 'ch1', 'dbb0', 'dhh0', 'dbh0', 'dhb0')))
    for cn in COL:
        a, b = RES['RGCBQ'][cn], RES['RGC2BQ'][cn]
        check('%s rho G c poles kinematics independent (Fb, Fh)' % cn,
              pole(a['cb0'] - b['cb0']) == 0 and pole(a['ch0'] - b['ch0']) == 0)
    r = RES['RGCBQ']['CAS2']
    Fb, Fh = sp.expand(-r['cb0']), sp.expand(-r['ch0'])
    check('C2S2 rho G c identically zero (no C2S2 ghost graph)', all(RES[t]['C2S2'][k] == 0 for t in RES for k in RES[t]['C2S2']))
    check('CAS2 Fb pole = Track L3 cbar G c BMHV pole xi(5xi-9)/(96ep) (independent engine)',
          sp.expand(pole(Fb) - xi * (5 * xi - 9) / (96 * ep)) == 0)
    check('CAS2 xi=1: Fb pole = KS -1/(12ep) sum S2 -> -1/(24ep)', sp.expand(pole(Fb).subs(xi, 1) + R(1, 24) / ep) == 0)
    check('CAS2 xi=1: Fh pole = KS +1/(9ep) sum S2 -> 1/(18ep) (rho-hat G-hat c and (dhat cbar) Ghat c)',
          sp.expand(pole(Fh).subs(xi, 1) - R(1, 18) / ep) == 0)
    OUT['rgc'] = dict(Fb=Fb, Fh=Fh, Fb2=sp.expand(-RES['RGC2BQ']['CAS2']['cb0']), Fh2=sp.expand(-RES['RGC2BQ']['CAS2']['ch0']))
    print('  RESULT rho G c, C_A S2: Fbar poles %s ; Fhat poles %s' % (sp.factor(pole(Fb)), sp.factor(pole(Fh))))
    print('  finite parts (k1): Fbar %s ; Fhat %s' % (show(fin(Fb)), show(fin(Fh))))
    print('  finite parts (k2): Fbar %s ; Fhat %s' % (show(fin(OUT['rgc']['Fb2'])), show(fin(OUT['rgc']['Fh2']))))
    # cbar G c: Gamma^nu = p_alpha Gamma_rho^{alpha nu}:  gb = cb + pbar^2 dbb + phat^2 dhb, gh = ch + phat^2 dhh + pbar^2 dbh
    print('\n=== (b) cbar(p) G(0) c(p): identity with rho G c, and the cbar G c evanescent pole')
    Dc = load('CGCBQ')['two']
    Dr = load('RGCBQ')['two']
    for cn, mon in COL.items():
        Pb, Ph = cc(Dc['Pb'], mon), cc(Dc['Ph'], mon)
        v = {k: cc(x, mon) for k, x in Dr.items()}
        # p_alpha Gamma^{alpha nu} projected: pbar_nu (...) = Pbb + Phb ; phat_nu (...) = Pbh + Phh
        check('%s cbarGc = p.Gamma_rho (projections, all orders kept)' % cn,
              sp.expand(Pb - v['Pbb'] - v['Phb']) == 0 and sp.expand(Ph - v['Pbh'] - v['Phh']) == 0)
        gh0 = lt(sp.expand(-lc(Ph, 2)), 0)       # Ph = phat^2 gh = -eta gh ; ratio to tree -p: Fh^cGc = -gh
        if cn == 'CAS2':
            check('CAS2 cbarGc (dhat cbar) Ghat c pole = rho-hat pole (+ non-local dbh, pole free)',
                  sp.expand(pole(-gh0) - pole(Fh)) == 0)
    # =========================================================== GGG
    print('\n=== (c) GGG at (p,-p,0), d-dim external indices, p = pbar + phat to O(eta)')
    if not os.path.exists(os.path.join(HERE, 'res_GGGEBQ.pkl')):
        print('  (GGGE results not available yet)')
        print('\n%d checks, %d pass, %d FAIL' % (len(OK), sum(OK), len(OK) - sum(OK)))
        return
    D = load('GGGEBQ')
    one = D['one']
    two = D['two']
    res = {}
    for cn, mon in COL.items():
        c, chk = ggg_decompose({k: cc(x, mon) for k, x in two.items()}, 0)
        res[cn] = c
        for a, x in chk.items():
            check('%s machinery: P_%s(eta^0) = m c(eta^0) (no division by ep elsewhere) through ep^0' % (cn, a), x == 0)
        for XY in ('bb', 'bh', 'hb', 'hh'):
            F = F_of(c, XY)
            pl = {k: pole(x) for k, x in F.items()}
            print('  %s F_%s poles: FA %s | FB1 %s | FB2 %s' % (cn, XY, show(pl['FA']), show(pl['FB1']), show(pl['FB2'])))
            check('%s %s Bose symmetry FB1 = FB2 (poles and finite)' % (cn, XY), sp.expand(F['FB1'] - F['FB2']) == 0)
            check('%s %s local: FA = FB1 = FB2 in the poles (single operator M_%s), no L' % (cn, XY, XY),
                  sp.expand(pl['FA'] - pl['FB1']) == 0 and not pl['FA'].has(L))
            if cn == 'C2S2' and XY != 'bb':
                check('C2S2 %s identically zero (barred-index argument)' % XY, all(sp.expand(F[k]) == 0 for k in F))
        nl = ['Vbbh', 'Vbhb', 'Vhbb']
        for a in nl:
            if pole(c[a][0]) != 0:
                print('     non-zero pole in %s: %s' % (a, show(pole(c[a][0]))))
        check('%s non-local V_bbh, V_bhb, V_hbb (eta^0) pole free' % cn, all(pole(c[a][0]) == 0 for a in nl))
        check('%s non-local V_bbb (eta^0) pole free' % cn, pole(c['Vbbb'][0]) == 0)
        F1 = F_of(c, 'bb', 1)
        for k, x in F1.items():
            if pole(x) != 0:
                print('     O(eta) pole in bb %s: %s' % (k, show(pole(x))))
        check('%s 4-dim sector eta-independent at O(eta): poles of c_bb^(1) vanish, V_bbb^(1) pole free' % cn,
              all(pole(x) == 0 for x in F1.values()) and pole(c['Vbbb'][1]) == 0)
    L8r = pickle.load(open(os.path.join(HERE, '..', 'trackL8', 'res_GGGBQ.pkl'), 'rb'))
    same = all(sp.expand(lc(two[a], 0) - L8r['two'][q]) == 0 for a, q in (('Abb', 'Q1'), ('B1bb', 'Q2'), ('B2bb', 'Q3'), ('Vbbb', 'Q4')))
    check('eta^0 barred projections (two loops + ct graphs, full functions incl. L, z3) = calc/trackL8 res_GGGBQ.pkl', same)
    same1 = all(sp.expand(lc(one[a], 0) - L8r['one'][q]) == 0 for a, q in (('Abb', 'Q1'), ('B1bb', 'Q2'), ('B2bb', 'Q3'), ('Vbbb', 'Q4')))
    check('eta^0 barred projections, one loop = calc/trackL8', same1)
    L8 = {'C2S2': (xi + 1) / (6 * ep), 'CAS2': -(2 * xi + 3) / (4 * ep ** 2) + (18 * xi ** 2 - 87 * xi + 136) / (288 * ep)}
    for cn in COL:
        check('%s F_bb pole = Track L8 barred GGG pole (E21)' % cn, sp.expand(pole(F_of(res[cn], 'bb')['FA']) - L8[cn]) == 0)
    KS = {'bh': -R(91, 96) / ep ** 2 + R(2477, 1152) / ep, 'hb': -R(65, 96) / ep ** 2 + R(619, 1152) / ep,
          'hh': R(7, 8) / ep ** 2 - R(347, 288) / ep}
    Fev = {}
    for XY in ('bh', 'hb', 'hh'):
        F = F_of(res['CAS2'], XY)['FA']
        Fev[XY] = F
        check('CAS2 %s poles at xi=1 = KS 2504.06080 (4.11) / 2' % XY, sp.expand(pole(F).subs(xi, 1) - KS[XY] / 2) == 0)
        print('  RESULT GGG C_A S2 M_%s: poles %s | finite (eta^0) %s' % (XY, show(pole(F)), show(fin(F))))
    OUT['ggg'] = Fev
    # one-loop check: the S2 one-loop GGG (fermion triangle) evanescent poles = BM's evanescent one-loop cubic ct (none)
    o, _ = ggg_decompose({k: cc(x, S2) for k, x in one.items()}, 1)
    for XY in ('bh', 'hb', 'hh'):
        F = F_of(o, XY)
        print('  one loop S2 %s: FA %s' % (XY, show(lt(F['FA'], 0))))
    check('one loop S2: evanescent GGG structures pole free (BM: no evanescent one-loop cubic counterterm)',
          all(pole(F_of(o, XY)[k]) == 0 for XY in ('bh', 'hb', 'hh') for k in ('FA', 'FB1', 'FB2')))
    check('one loop S2: F_bb pole = -2/(3ep) x tree... (BM singular -2/(3 ep) S2 Sbar_YM cancels +2/(3ep))',
          sp.expand(pole(F_of(o, 'bb')['FA']) - R(2, 3) / ep) == 0)
    pickle.dump(OUT, open(os.path.join(HERE, 'results.pkl'), 'wb'))
    # =========================================================== summary in KS normalisation
    print('\n=== (d) two-loop evanescent singular counterterms in KS units')
    print('   Y = function pole per C_A S2 (two-loop graphs + one-loop ct graphs; the counterterm vertex is -Y x vertex of M).')
    print('   KS 2504.06080 print 2Y as the coefficient of sum_R S2 (SU(2), C_A = 2); the sign dictionary is fixed by the')
    print('   barred entries (L8/E21 GGG, L3 cbar G c), which match KS the same way.')
    for XY, nm in (('bh', '(dbar Gtilde-hat) Ghat Gbar'), ('hb', '(dhat Gtilde-bar) Gbar Ghat'), ('hh', '(dhat Gtilde-hat) Ghat Ghat')):
        print('   GGG %s: Y = %s ; KS-printed 2Y = %s' % (nm, sp.factor(pole(Fev[XY])), sp.factor(2 * pole(Fev[XY]))))
    print('   rho-hat G-hat c = (dhat cbar) Ghat c: Y = %s ; 2Y = %s' % (sp.factor(pole(Fh)), sp.factor(2 * pole(Fh))))
    print('   rho-bar G-bar c = (dbar cbar) Gbar c: Y = %s ; 2Y = %s' % (sp.factor(pole(Fb)), sp.factor(2 * pole(Fb))))
    print('\n%d checks, %d pass, %d FAIL' % (len(OK), sum(OK), len(OK) - sum(OK)))


if __name__ == '__main__':
    main()
