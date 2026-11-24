"""Track J5n analysis.  Reads res3_<func><scheme>_<class>.pkl (j5n.py, ftri.py).

Functions (ratios to the tree, phat = 0):  T = transverse gluon form factor (projection PT), Gt = ghost two-point (P1),
V = cbar(p) G(0) c(p) vertex (Pb).  Orders: one loop (L1), two loops (L2 = cls Q two-loop + one-loop x one-loop ct,
plus the pure-gauge C_A^2 part is not needed), three loops in the S2^2 colours (A..G, F).
Renormalized function = bare sum with local poles removed (MS-bar; non-local poles must cancel), LIM d -> 4.
RG (sec. 3 of the note): [-2 d_L + beta_a d_a + beta_xi d_xi - gam_X] R_X = 0, beta_xi = -xi gam_T,
beta_a/(2a) = gam_Gt + gam_T/2 - gam_V, beta_a = -2 a^2 (b0 + b1 a + b2 a^2)."""
import os, sys, pickle, glob
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ep, xi, L, C2, CA, S2, a = sp.symbols('ep xi L C2 CA S2 a')
R = sp.Rational
OK = []


def check(label, cond):
    OK.append(bool(cond))
    print('  [%s] %s' % ('PASS' if cond else 'FAIL', label), flush=True)


KEY = {'GG': 'PT', 'G': 'P1', 'CGC': 'Pb'}
NAME = {'GG': 'T', 'G': 'Gt', 'CGC': 'V'}


NCONF = {}


def load(func, sch, cl):
    """sum over configurations; pieces run in configuration ranges (res3_<..>_<cl>_<lo>-<hi>.pkl, here or in
    lenore/) are merged, each configuration (unique label) counted once; returns None if incomplete"""
    fns = glob.glob(os.path.join(HERE, 'res3_%s%s_%s.pkl' % (func, sch, cl)))
    fns += glob.glob(os.path.join(HERE, 'res3_%s%s_%s_*-*.pkl' % (func, sch, cl)))
    fns += glob.glob(os.path.join(HERE, 'lenore', '*', 'res3_%s%s_%s*.pkl' % (func, sch, cl)))
    seen = {}
    for fn in fns:
        for lab, order, v in pickle.load(open(fn, 'rb')):
            seen.setdefault(lab, v[KEY[func]])
    if cl != 'F':
        import j5n
        n = NCONF.setdefault((func, cl), len(j5n.configs(func, cl)))
    else:
        n = 4
    if len(seen) != n:
        return None
    return sp.expand(sum(seen.values()))


def norm(func, x):
    """projection -> ratio to the tree"""
    if func == 'GG':
        return sp.expand(x / sp.I)
    return sp.expand(x)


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


def split(x):
    """(local poles, non-local pole part, finite part)"""
    x = sp.expand(x)
    pol = sum(x.coeff(ep, -n) * ep ** -n for n in (1, 2, 3))
    nonloc = sp.expand(pol - pol.subs(L, 0))
    return sp.expand(pol.subs(L, 0)), nonloc, sp.expand(x.coeff(ep, 0))


CL3 = {'GG': ['A', 'B', 'C', 'D', 'E', 'F', 'G'], 'G': ['A'], 'CGC': ['A', 'B', 'D']}
MON3 = {'CAS2^2': CA * S2 ** 2, 'C2S2^2': C2 * S2 ** 2}
MON2 = {'CAS2': CA * S2, 'C2S2': C2 * S2, 'S2^2': S2 ** 2}
MON1 = {'CA': CA, 'S2': S2}


def renormalized(sch):
    """{func: {order: {colour: (poles, finite)}}} and the full finite functions as polynomials in a, colours"""
    out = {}
    full = {}
    for func in ('GG', 'G', 'CGC'):
        out[func] = {}
        F = 1
        for order, cls, mons in ((1, ['L1'], MON1), (2, ['L2'], MON2), (3, CL3[func], MON3)):
            tot = 0
            miss = []
            for cl in cls:
                x = load(func, sch, cl)
                if x is None:
                    miss.append(cl)
                else:
                    tot += x
            tot = norm(func, tot)
            out[func][order] = {}
            for nm, mon in mons.items():
                if order == 2 and nm == 'CA^2':
                    continue
                pl, nl, fn = split(cc(tot, mon))
                if sch == 'B' and func == 'GG' and order == 1 and nm == 'S2':
                    # tree-level insertion of BM's finite one-loop GG counterterm (S2/6)(5 S_GG - int G d^2 G) quadratic
                    # part: i S2 [-(5/6) Tbar + (1/3) gbar qbar^2]  ->  T += 5/6 - 1/3
                    fn = sp.expand(fn + R(1, 2))
                out[func][order][nm] = (pl, nl, fn, miss)
                F += a ** order * mon * fn
        full[func] = sp.expand(F)
    return out, full


def rg_extract(full, sch):
    """solve the three RG equations order by order; returns gammas and b's"""
    T, Gt, V = full['GG'], full['G'], full['CGC']
    gs = {}
    unknown = []
    gam = {}
    for X in ('T', 'Gt', 'V'):
        g = 0
        for n in (1, 2, 3):
            mons = {1: [CA, S2], 2: [CA * S2, C2 * S2, S2 ** 2], 3: [CA * S2 ** 2, C2 * S2 ** 2]}[n]
            for m in mons:
                s = sp.Symbol('g%s_%d_%s' % (X, n, str(m).replace('*', '').replace('**', '')))
                unknown.append(s)
                g += a ** n * m * s
        gam[X] = g
    bA = gam['Gt'] + gam['T'] / 2 - gam['V']          # = beta_a/(2a)
    beta = 2 * a * bA
    bxi = -xi * gam['T']
    eqs = []
    allmons = {1: [CA, S2], 2: [CA * S2, C2 * S2, S2 ** 2], 3: [CA * S2 ** 2, C2 * S2 ** 2]}
    res = {}
    for X, F in (('T', T), ('Gt', Gt), ('V', V)):
        E = sp.expand(-2 * sp.diff(F, L) + beta * sp.diff(F, a) + bxi * sp.diff(F, xi) - gam[X] * F)
        E = sp.series(E, a, 0, 4).removeO()
        res[X] = sp.expand(E)
    sol = {}
    for n in (1, 2, 3):
        for X in ('T', 'Gt', 'V'):
            En = sp.expand(res[X].coeff(a, n).subs(sol))
            for m in allmons[n]:
                c = cc(En, m)
                s = [u for u in unknown if u.name.startswith('g%s_%d_' % (X, n)) and u.name.endswith(str(m).replace('*', '').replace('**', ''))]
                c0 = sp.expand(c.subs(L, 0))
                if s:
                    v = sp.solve(c0, s[0])
                    if v:
                        sol[s[0]] = sp.simplify(v[0])
                # consistency: the L^k (k >= 1) coefficients must vanish
                rest = sp.expand(sp.expand(c.subs(sol)) - sp.expand(c.subs(sol)).subs(L, 0))
                if n < 3 or m in (CA * S2 ** 2, C2 * S2 ** 2):
                    check('%s RG consistency %s order %d colour %s (higher logs)' % (sch, X, n, m), sp.simplify(rest) == 0)
    g = {X: sp.expand(gam[X].subs(sol)) for X in gam}
    bA_ = sp.expand(bA.subs(sol))
    b = {n - 1: sp.expand(-bA_.coeff(a, n)) for n in (1, 2, 3)}
    return g, b


def main():
    data = {}
    for sch in ('B', 'N'):
        print('==== scheme', sch)
        ren, full = renormalized(sch)
        for func in ren:
            for order in ren[func]:
                for nm, (pl, nl, fn, miss) in ren[func][order].items():
                    if miss:
                        print('  %s order %d %s: MISSING classes %s' % (NAME[func], order, nm, miss))
                    check('%s %s order %d %s: non-local poles cancel' % (sch, NAME[func], order, nm), sp.simplify(nl) == 0)
                    print('     local poles:', sp.collect(pl, ep, sp.factor))
                    print('     finite     :', sp.collect(fn, L, sp.factor))
        g, b = rg_extract(full, sch)
        data[sch] = (g, b, full)
        for X in g:
            print('  gamma_%s =' % X, sp.collect(g[X], [a, C2, CA, S2], sp.factor))
        for n in b:
            print('  b%d =' % n, sp.collect(b[n], [C2, CA, S2], sp.factor))
    print('==== comparison')
    gB, bB, _ = data['B']
    gN, bN, _ = data['N']
    b0 = R(11, 3) * CA - R(2, 3) * S2
    b1 = R(34, 3) * CA ** 2 - R(10, 3) * CA * S2 - 2 * C2 * S2
    check('b0 both schemes', sp.expand(bB[0] - b0) == 0 and sp.expand(bN[0] - b0) == 0)
    check('b1 S2 parts both schemes', all(sp.expand(cc(bb[1], m) - cc(b1, m)) == 0 for bb in (bB, bN) for m in (CA * S2, C2 * S2)))
    for nm, m in MON3.items():
        dB, dN = sp.factor(cc(bB[2], m)), sp.factor(cc(bN[2], m))
        print('  b2[%s]: BMHV %s ; NDR %s ; BMHV - NDR %s' % (nm, dB, dN, sp.factor(dB - dN)))
    check('NDR b2[CA S2^2] = 158/27 x 1/4 = 79/54 (Tarasov-Vladimirov-Zharkov, Larin-Vermaseren, Weyl = half Dirac)',
          sp.simplify(cc(bN[2], CA * S2 ** 2) - R(79, 54)) == 0)
    check('NDR b2[C2 S2^2] = 44/9 x 1/4 = 11/9', sp.simplify(cc(bN[2], C2 * S2 ** 2) - R(11, 9)) == 0)
    # prediction (sec. 2 of the note): b2B - b2N = 2 b1 c1 + 2 b0 c1^2 - 2 b0 c2(xi) - 2 gamma_G1 xi c2'(xi),
    # c1 = z_g1 = -5/12 S2, c2 = z_g2: longitudinal convention, z_g2 = (z_g + z_G/2)(E12) - Delta_T/2 (L8)
    c1 = -R(5, 12) * S2
    zgzG = -(60 * xi ** 2 - 243 * xi + 1775) / sp.Integer(3456) * CA * S2
    DT = (747 + 337 * xi - 30 * xi ** 2) / sp.Integer(864) * CA * S2 + (245 - 167 * xi) / sp.Integer(432) * C2 * S2 \
        - R(25, 72) * S2 ** 2
    c2 = sp.expand(zgzG - DT / 2)
    gG1 = (-R(13, 6) + xi / 2) * CA + R(2, 3) * S2
    pred = sp.expand(2 * b1 * c1 + 2 * b0 * c1 ** 2 - 2 * b0 * c2 - 2 * gG1 * xi * sp.diff(c2, xi))
    for nm, m in MON3.items():
        dd = sp.factor(cc(bB[2], m) - cc(bN[2], m))
        pp = sp.factor(cc(pred, m))
        print('  prediction b2B - b2N [%s] = %s ; computed %s' % (nm, pp, dd))
        check('b2B - b2N [%s] = prediction (xi-independent)' % nm, sp.simplify(dd - pp) == 0)
    print('  prediction (other colours, not computed here):', sp.collect(sp.expand(pred - sum(cc(pred, m) * m for m in MON3.values())), [CA, C2, S2], sp.factor))
    pickle.dump({'B': (gB, bB), 'N': (gN, bN)}, open(os.path.join(HERE, 'rg.pkl'), 'wb'))
    print('%d checks, %d pass' % (len(OK), sum(OK)))


if __name__ == '__main__' and len(sys.argv) == 1:
    main()


def conversion(fullB, fullN):
    """BMHV = NDR o (finite conversion):  T_B = e^{zT} T_N(a e^{2 zg}, xi e^{zT}),  Gt_B = e^{zc} Gt_N(..),
    V_B = e^{zc + zT/2 + zg} V_N(..).  The z's (no L) are fitted order by order from the L^0 terms; every L-dependent
    term at every order is then a prediction.  Returns the fitted z's and the list of residuals."""
    mons = {1: [CA, S2], 2: [CA * S2, C2 * S2, S2 ** 2], 3: [CA * S2 ** 2, C2 * S2 ** 2]}
    Z = {}
    syms = []
    for X in ('T', 'c', 'g'):
        z = 0
        for n in (1, 2, 3):
            for m in mons[n]:
                s = sp.Symbol('z%s_%d_%s' % (X, n, str(m).replace('*', '')))
                syms.append(s)
                z += a ** n * m * s
        Z[X] = z
    xs = sp.Symbol('xs')
    out = {}
    for nm, F, zX in (('T', 'GG', Z['T']), ('Gt', 'G', Z['c']), ('V', 'CGC', Z['c'] + Z['T'] / 2 + Z['g'])):
        FN = fullN[F].subs(xi, xs)
        FN = FN.subs(a, a * sp.exp(2 * Z['g'])).subs(xs, xi * sp.exp(Z['T']))
        pr = sp.expand(sp.series(sp.exp(zX) * FN, a, 0, 4).removeO())
        out[nm] = sp.expand(fullB[F] - pr)
    sol = {}
    resid = []
    for n in (1, 2, 3):
        for m in mons[n]:
            eqs = []
            for nm in out:
                c = cc(sp.expand(out[nm].coeff(a, n).subs(sol)), m)
                eqs.append((nm, c))
            unk = [s for s in syms if s.name.endswith('_%d_%s' % (n, str(m).replace('*', '')))]
            s0 = sp.solve([c.subs(L, 0) for _, c in eqs], unk, dict=True)
            if s0:
                sol.update({k: sp.factor(v) for k, v in s0[0].items()})
            for nm, c in eqs:
                r = sp.simplify(sp.expand(c.subs(sol)))
                resid.append((n, m, nm, r))
    return sol, resid


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'conv':
    _, fB = renormalized('B')
    _, fN = renormalized('N')
    sol, resid = conversion(fB, fN)
    for k, v in sol.items():
        print('  ', k, '=', v)
    for n, m, nm, r in resid:
        check('conversion: %s order %d colour %s, all L-dependence predicted (residual %s)' % (nm, n, m, r), r == 0)
    zg2 = {'CAS2': (-431 * xi - 3269) / sp.Integer(3456), 'C2S2': -(245 - 167 * xi) / sp.Integer(864)}
    for k, v in sol.items():
        if k.name.startswith('zg_2_'):
            tag = k.name[5:]
            if tag in zg2:
                check('z_g2[%s] = E12/E13 longitudinal value %s' % (tag, zg2[tag]), sp.simplify(v - zg2[tag]) == 0)
    print('%d checks, %d pass' % (len(OK), sum(OK)))
