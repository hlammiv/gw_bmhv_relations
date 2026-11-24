"""Track L10 (GG5) analysis: assemble the projections, solve for the structure coefficients, ratios to the tree,
poles, L dependence, checks.  Reads res_<run>.pkl written by run.py parse.  Output: analysis.out (via stdout).

Units: F = (coefficient of a local structure in the graphs) / (its tree value); two-loop part in a^2, colour
coefficients of cCA (= C_A S2) and cC2 (= C2 S2); one-loop part (class l1) in a.  L = ln(-p^2/mu^2) restored by
(-p^2)^{-L eps} per loop: two-loop graphs x exp(-2 eps L), one-loop graphs with one counterterm x exp(-eps L).
mh (hat-space trace) and nb = d - mh are independent symbols in the FORM output; mh -> d-4 = -2 eps here.
"""
import os, sys, pickle
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ep, epi, xi, cT, ce, cCA, cC2, mh, hh, hq, inb1, L = sp.symbols('ep epi xi cT ce cCA cC2 mh hh hq inb1 L')
c3, c4 = sp.symbols('c3 c4')   # BM finite GGG coefficient (1/6) and finite Tr_R[T^4] quartic coefficient (1)
z2, z3 = sp.symbols('z2 z3')
d = 4 - 2 * ep
nb = d - mh
NORD = 0          # keep through ep^NORD

TREE = {'K0': {'A': 2, 'B1': -1, 'B2': -1, 'V': 0},
        'K1': {'A': 2, 'B1': -1, 'B2': -1, 'Av': 0, 'B1v': 0, 'B2v': 0},
        'K2': {'A': 1, 'B1': 1, 'B2': -2, 'Av': 0, 'B1v': 0, 'B2v': 0}}
KIN = {'bb': 'K0', 'bh': 'K0', 'hb': 'K1', 'hh': 'K1', 'hb2': 'K2', 'bh2': 'K2'}

CHECKS = []
DIAG = []


def check(name, ok, diag=False):
    """diag=True: K2 B-structure entries.  The first soft-momentum derivative there is IR-unsafe by construction
    (note Sec. 5), so these entries are diagnostics expected to differ from the UV values, not tests of the result."""
    if diag:
        DIAG.append((name, bool(ok)))
        print('DIAG  %-70s %s' % (name, 'equal' if ok else 'differs (expected: IR-unsafe)'))
        return
    CHECKS.append((name, bool(ok)))
    print('CHECK %-70s %s' % (name, 'pass' if ok else 'FAIL'))


def is_diag(run, k):
    return run.split('-')[0] in ('hb2', 'bh2') and k[:2] in ('B1', 'B2')


def load(run, raw=False):
    """raw=False: c3, c4 at BM's values (the main analysis); their sensitivity is done separately by sens()"""
    fn = os.path.join(HERE, 'res_%s.pkl' % run)
    if not os.path.exists(fn):
        return None
    res = pickle.load(open(fn, 'rb'))
    if raw:
        return res
    return {k: v.subs({c3: sp.Rational(1, 6), c4: 1}) for k, v in res.items()}


def sens(run):
    """d/dc3 and d/dc4 of the two-loop F (c3, c4 enter only the one-loop counterterm graphs, linearly)"""
    res = load(run, raw=True)
    if res is None:
        return
    base = run.split('-')[0]
    kin = KIN[base]
    tree = TREE[kin]
    keys = {'bb': ('A', 'B1', 'B2', 'V'), 'bh': ('A', 'B1', 'B2'), 'hh': ('A', 'B1', 'B2'),
            'bh2': ('A', 'B1', 'B2')}.get(base, tuple(TREE[kin]))
    for cc, nm in ((c3, 'c3 (BM 1/6)'), (c4, 'c4 (Tr_R[T^4], BM 1)')):
        P = {k: 0 for k in keys}
        for (pn, cl, gi), v in res.items():
            if cl == 'ct':
                P[pn] += sp.diff(v, cc)
        ncheck = len(CHECKS)
        sol = solve(base, P)
        del CHECKS[ncheck:]
        for k in keys:
            ct = sp.expand(series(sol[k] * sp.exp(-ep * L), -1))
            tv = tree.get(k, 0)
            f = sp.expand(ct / tv) if tv else ct
            print('  SENS %-4s d/d%-22s %-4s C_A S2: ep^-2: %s | ep^-1: %s | C2 S2 ep^-1: %s' % (
                run, nm, k, sp.factor(f.coeff(cCA).coeff(ep, -2)), sp.factor(f.coeff(cCA).coeff(ep, -1)),
                sp.factor(f.coeff(cC2).coeff(ep, -1))))


def sums(res):
    out = {}
    for (pn, cl, gi), v in res.items():
        out.setdefault(cl, {}).setdefault(pn, 0)
        out[cl][pn] += v
    return out


def solve(run, P):
    """P: dict projection -> expression; returns dict structure -> coefficient (exact in mh)"""
    s = {}
    p2 = -1
    if run == 'bb':
        c = sp.symbols('c1:5')
        eqs = [sp.Eq(P['A'], p2 * (nb * c[0] + c[1] + c[2] + c[3])),
               sp.Eq(P['B1'], p2 * (c[0] + nb * c[1] + c[2] + c[3])),
               sp.Eq(P['B2'], p2 * (c[0] + c[1] + nb * c[2] + c[3])),
               sp.Eq(P['V'], p2 ** 2 * (c[0] + c[1] + c[2] + c[3]))]
        sol = sp.solve(eqs, c, dict=True)[0]
        return {'A': sol[c[0]], 'B1': sol[c[1]], 'B2': sol[c[2]], 'V': sol[c[3]]}
    if run == 'bh':
        for k in ('A', 'B1', 'B2'):
            check('bh projection %s vanishes at mh = 0 (exact hat-trace factor)' % k, sp.expand(P[k]).subs(mh, 0) == 0)
        return {k: P[k] / (mh * p2) for k in ('A', 'B1', 'B2')}
    if run in ('hb', 'hb2'):
        out = {}
        for k in ('A', 'B1', 'B2'):
            a, v = sp.symbols('a v')
            sol = sp.solve([sp.Eq(P[k] / hh, nb * a + v), sp.Eq(P[k + 'v'] / hh, p2 * (a + v))], [a, v], dict=True)[0]
            out[k] = sol[a]
            out[k + 'v'] = sol[v]
        return out
    if run == 'hh':
        x, y, z = sp.symbols('x y z')
        sol = sp.solve([sp.Eq(P['A'] / hh, mh * x + y + z), sp.Eq(P['B1'] / hh, x + mh * y + z),
                        sp.Eq(P['B2'] / hh, x + y + mh * z)], [x, y, z], dict=True)[0]
        return {'A': sol[x], 'B1': sol[y], 'B2': sol[z]}
    if run == 'bh2':
        for k in ('A', 'B1', 'B2'):
            check('bh2 projection %s vanishes at mh = 0 (exact hat-trace factor)' % k, sp.expand(P[k]).subs(mh, 0) == 0)
        return {k: P[k] / (mh * hq) for k in ('A', 'B1', 'B2')}
    raise ValueError(run)


def series(ex, n=NORD):
    ex = ex.subs({epi: 1 / ep, inb1: 1 / (nb - 1)}).subs(mh, -2 * ep)
    return sp.expand(sp.series(ex, ep, 0, n + 1).removeO())


def lau(ex, k):
    return sp.factor(sp.expand(ex).coeff(ep, k))


def analyse(run):
    res = load(run)
    if res is None:
        print('== %s: no results' % run)
        return None
    print('\n== run %s (%s), %d graph-projections' % (run, KIN[run.split('-')[0]], len(res)))
    S = sums(res)
    base = run.split('-')[0]
    kin = KIN[base]
    out = {}
    for cl in ('l1', 'l2', 'ct'):
        if cl not in S:
            continue
        # every projection must be present (zero ones are pruned, so fill)
        keys = {'bb': ('A', 'B1', 'B2', 'V'), 'bh': ('A', 'B1', 'B2'), 'hh': ('A', 'B1', 'B2'),
                'bh2': ('A', 'B1', 'B2')}.get(base, tuple(TREE[kin]))
        P = {k: S[cl].get(k, 0) for k in keys}
        out[cl] = solve(base, P)
    tree = TREE[kin]
    F = {}
    if 'l1' in out:
        F1 = {}
        for k, v in out['l1'].items():
            if tree.get(k):
                F1[k] = series(v / tree[k], 0)
        print('one loop (class l1), per structure, ratio to tree:')
        for k, v in F1.items():
            print('  %s: CA pole %s | S2 pole %s' % (k, lau(v.coeff(cCA), -1), lau(v.subs(cCA, 0), -1)))
        F['l1'] = F1
    if 'l2' in out and 'ct' in out:
        F2 = {}
        for k in out['l2']:
            tv = tree.get(k, 0)
            l2 = series(out['l2'][k] * sp.exp(-2 * ep * L), NORD)
            ct = series(out['ct'].get(k, 0) * sp.exp(-ep * L), NORD)
            tot = sp.expand(l2 + ct)
            F2[k] = (tot / tv) if tv else tot
        F['l2'] = F2
        print('two loops (graphs + one-loop counterterm graphs):')
        for k, v in F2.items():
            for cn, cs in (('C_A S2', cCA), ('C2 S2', cC2)):
                vv = sp.expand(v.coeff(cs))
                print('  %-4s %-7s ep^-2: %s' % (k, cn, lau(vv, -2)))
                print('  %-4s %-7s ep^-1: %s' % (k, cn, lau(vv, -1)))
                if NORD >= 0:
                    print('  %-4s %-7s ep^0 : %s' % (k, cn, sp.collect(sp.expand(vv.coeff(ep, 0)), L, sp.factor)))
    return F


L9 = {  # worker values (trackL_gauge_evanescent.tex, E21) per C_A S2, poles (ep^-2, ep^-1) at BM's c_T = 5/6
    'bb': (-(2 * xi + 3) / sp.Integer(4), (18 * xi ** 2 - 87 * xi + 136) / sp.Integer(288)),
    'bh': (-(16 * xi ** 2 - 32 * xi + 289) / sp.Integer(576), (3200 * xi ** 2 - 3592 * xi + 37547) / sp.Integer(34560)),
    'hb': (-(8 * xi ** 2 + 4 * xi + 183) / sp.Integer(576), (2680 * xi ** 2 - 10444 * xi + 17049) / sp.Integer(34560)),
    'hh': (-(6 * xi ** 2 - 13 * xi - 56) / sp.Integer(144), (186 * xi ** 2 + 221 * xi - 1448) / sp.Integer(1728))}
KS = {'bb': (-sp.Rational(5, 2), sp.Rational(67, 144)), 'bh': (-sp.Rational(91, 96), sp.Rational(2477, 1152)),
      'hb': (-sp.Rational(65, 96), sp.Rational(619, 1152)), 'hh': (sp.Rational(7, 8), -sp.Rational(347, 288))}
BLOCK = {'bb': 'bb', 'bh': 'bh', 'bh2': 'bh', 'hb': 'hb', 'hb2': 'hb', 'hh': 'hh'}
BM = {cT: sp.Rational(5, 6), ce: 1, c3: sp.Rational(1, 6), c4: 1}


def checks(allF):
    poles = {}
    for run, F in allF.items():
        if not F:
            continue
        base = run.split('-')[0]
        if 'l1' in F:
            for k, v in F['l1'].items():
                check('%s one-loop YM pole %s = (9xi-17)/12' % (run, k), sp.simplify(lau(v.coeff(cCA), -1) - (9 * xi - 17) / 12) == 0,
                      is_diag(run, k))
                s2 = sp.Rational(2, 3) if base == 'bb' else 0
                check('%s one-loop S2 triangle pole %s = %s' % (run, k, s2), sp.simplify(lau(v.subs(cCA, 0), -1) - s2) == 0)
        if 'l2' not in F:
            continue
        F2 = F['l2']
        loc = [k for k in ('A', 'B1', 'B2') if k in F2]
        for cs, cn in ((cCA, 'CA'), (cC2, 'C2')):
            pv = {}
            for k in loc:
                v = sp.expand(F2[k].coeff(cs).subs(ce, 1))          # BM's evanescent GG counterterm on; c_T symbolic
                pv[k] = (sp.expand(v.coeff(ep, -2)), sp.expand(v.coeff(ep, -1)))
                vce = sp.expand(F2[k].coeff(cs))
                if any(sp.diff(vce.coeff(ep, j), L) != 0 for j in (-2, -1)):
                    print('  note: %s %s %s: with ce != 1 the poles contain L (non-local); L/ep coefficient: %s' % (
                        run, cn, k, sp.factor(sp.diff(vce.coeff(ep, -1), L))))
                check('%s %s %s poles L-free' % (run, cn, k), all(sp.diff(x, L) == 0 for x in pv[k]), is_diag(run, k))
            for k in loc[1:]:
                check('%s %s locality F_%s = F_A (poles)' % (run, cn, k),
                      all(sp.simplify(a - b) == 0 for a, b in zip(pv[k], pv['A'])), is_diag(run, k))
            for k in F2:
                if k.endswith('v') or k == 'V':
                    v = sp.expand(F2[k].coeff(cs).subs(ce, 1))
                    check('%s %s non-local %s pole-free' % (run, cn, k), v.coeff(ep, -2) == 0 and sp.simplify(v.coeff(ep, -1)) == 0,
                          is_diag(run, k))
            poles[(run, cn)] = pv['A']
            if cn == 'C2':
                if base == 'bb':
                    check('%s C2S2 M_bb = (xi+1)/(6ep)' % run, pv['A'][0] == 0 and sp.simplify(pv['A'][1] - (xi + 1) / 6) == 0)
                else:
                    check('%s C2S2 hatted block zero' % run, all(x == 0 for x in pv['A']))
    print('\n== results per C_A S2 (poles of F, = minus the singular counterterm), symbolic c_T, ce:')
    for (run, cn), (p2, p1) in poles.items():
        if cn != 'CA':
            continue
        b = BLOCK[run.split('-')[0]]
        print('%-6s M_%s: ep^-2: %s' % (run, b, sp.factor(p2)))
        print('%-6s M_%s: ep^-1: %s' % (run, b, sp.collect(sp.expand(p1), [cT], sp.factor)))
        q2, q1 = sp.factor(p2.subs(BM)), sp.factor(p1.subs(BM))
        print('       BM set (c_T=5/6, ce=1): %s /ep^2 + %s /ep' % (q2, q1))
        print('       c_T derivative of single pole: %s ; double pole c_T-free: %s' % (sp.factor(sp.diff(p1, cT)), sp.diff(p2, cT) == 0))
        print('       SW-type c_T = 0: %s /ep^2 + %s /ep' % (sp.factor(p2.subs(cT, 0)), sp.factor(p1.subs(cT, 0))))
        print('       Landau xi=0 (BM set): %s /ep^2 + %s /ep' % (q2.subs(xi, 0), q1.subs(xi, 0)))
        print('       xi=1 in KS units (x2): %s /ep^2 + %s /ep' % (2 * q2.subs(xi, 1), 2 * q1.subs(xi, 1)))
        if b in L9:
            check('%s M_%s = L9 (both poles, general xi, BM set)' % (run, b),
                  sp.simplify(q2 - L9[b][0]) == 0 and sp.simplify(q1 - L9[b][1]) == 0)
            check('%s M_%s = KS (4.11) at xi=1' % (run, b),
                  sp.simplify(2 * q2.subs(xi, 1) - KS[b][0]) == 0 and sp.simplify(2 * q1.subs(xi, 1) - KS[b][1]) == 0)
    for a, b in (('hb', 'hb2'), ('bh', 'bh2')):
        if (a, 'CA') in poles and (b, 'CA') in poles:
            check('kinematics K1 vs K2 poles equal (%s, %s)' % (a, b),
                  all(sp.simplify(x - y) == 0 for x, y in zip(poles[(a, 'CA')], poles[(b, 'CA')])))


def main():
    runs = sys.argv[1:] or ['bb', 'bh', 'hb', 'hh', 'hb2', 'bh2']
    allF = {}
    for r in runs:
        allF[r] = analyse(r)
    print('\n== sensitivity to the finite GGG coefficient c3 and the finite Tr_R[T^4] quartic coefficient c4 '
          '(F per structure; zero entries omitted by nothing: all printed)')
    for r in runs:
        if '-t1' not in r:
            sens(r)
    checks(allF)
    pickle.dump(allF, open(os.path.join(HERE, 'F.pkl'), 'wb'))
    print('\n%d checks, %d pass' % (len(CHECKS), sum(1 for _, o in CHECKS if o)))
    print('%d diagnostic K2 B-structure entries (IR-unsafe by construction, not tests): %d differ from the UV value, '
          '%d equal' % (len(DIAG), sum(1 for _, o in DIAG if not o), sum(1 for _, o in DIAG if o)))


if __name__ == '__main__':
    main()
