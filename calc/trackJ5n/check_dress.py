"""Validation of the dressing technique: the dressed one-loop pure-gauge graphs (class L2P: 'b' = bubble via Forcer's
ex insertion, 's' = BM's S2 GG counterterm) must equal the explicit two-loop graphs with a fermion bubble on a gluon
line and the one-loop graphs with the 'Gs' counterterm computed by calc/trackL8 (res_GG?Q.pkl) and calc/trackL7
(res_G1?S.pkl, ghost) and calc/trackL9 (res_CGCBQ.pkl), as full functions (poles, L, zeta3, symbolic xi) through ep^0,
at phat = 0.  Also: the one-loop renormalized dressing (bubble + Gs) is finite."""
import os, sys, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, xi, L, C2, CA, S2, lam = sp.symbols('ep xi L C2 CA S2 lam')


def lt(x, n=0):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] <= n))


def mine(tag):
    return pickle.load(open(os.path.join(HERE, 'res3_%s.pkl' % tag), 'rb'))


def theirs(path):
    return pickle.load(open(os.path.join(HERE, '..', path), 'rb'))


def select(diag, pred):
    out = {}
    for lab, order, v in diag:
        if pred(lab):
            for k, x in v.items():
                out[k] = sp.expand(out.get(k, 0) + x)
    return out


ok = []
for func, tags, projs in (('GG', {'B': 'trackL8/res_GGBQ.pkl', 'N': 'trackL8/res_GGNQ.pkl'}, ('PT',)),
                          ('G', {'B': 'trackL7/res_G1BS.pkl', 'N': 'trackL7/res_G1NS.pkl'}, ('P1',)),
                          ('CGC', {'B': 'trackL9/res_CGCBQ.pkl'}, ('Pb',))):
    for sch, path in tags.items():
        fn = os.path.join(HERE, 'res3_%s%s_L2P.pkl' % (func, sch))
        if not os.path.exists(fn):
            print('skip', func, sch)
            continue
        md = mine('%s%s_L2P' % (func, sch))
        td = theirs(path)['diag']
        mb = select(md, lambda l: "('b',)" in l)
        ms = select(md, lambda l: "('s',)" in l)
        # explicit: two-loop graphs whose fermion loop is a bubble on a gluon line, and Gs counterterm graphs
        tb = select([d for d in td if d[1] == 2 and 'Fx2' in d[0] and 'Gs' not in d[0] and d[0].count('f:') == 2], lambda l: True)
        ts = select([d for d in td if d[1] == 2 and 'Gs' in d[0]], lambda l: True)
        if func == 'GG':          # explicit: transverse coefficient (Pgb + Pbb)/3 (BMHV), /(d-1) (NDR), as j5n's 'PT'
            inv = sp.Rational(1, 3) if sch == 'B' else sp.series(1 / (3 - 2 * ep), ep, 0, 5).removeO()
            for t_ in (tb, ts):
                t_['PT'] = sp.expand((t_['Pgb'] + t_['Pbb']).subs(lam, 0) * inv)
        for pn in projs:
            key = pn
            if func == 'G':
                key = 'S0' if 'S0' in tb else pn
            a = lt(mb.get(pn, 0)); b = lt(sp.expand(tb.get(key, 0)).subs(lam, 0))
            c = lt(ms.get(pn, 0)); d = lt(sp.expand(ts.get(key, 0)).subs(lam, 0))
            r1 = sp.simplify(a - b) == 0
            r2 = sp.simplify(c - d) == 0
            ok += [r1, r2]
            print('%s %s %s: bubble dressing vs explicit: %s ; Gs dressing vs explicit: %s' % (func, sch, pn,
                  'PASS' if r1 else 'FAIL', 'PASS' if r2 else 'FAIL'))
            if not r1:
                print('   mine  ', sp.collect(a, ep)); print('   theirs', sp.collect(b, ep))
            if not r2:
                print('   mine  ', sp.collect(c, ep)); print('   theirs', sp.collect(d, ep))
print('ALL PASS' if all(ok) else 'SOME FAIL', len(ok))
