"""debug: vertex graph outer integral with the inner replaced by its pole part only"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, run, graphs, integ
from integ import *
ts = graphs.twoloop_A()
for n in (30, 31):
    t = ts[n]
    E = run.run_form(t['form'], 'dbg%d' % n, t['s'])
    typ, sig = t['inner']
    v = do_inner(E, 2, 1, sig)
    # pole part of the inner: replace placeholders C_* by their ep^-1 Laurent coefficient / ep
    sub = {}
    for s_ in v.free_symbols:
        if s_ in PH:
            lr = laurent_rat(PH[s_])
            sub[s_] = lr.get(-1, 0) / ep
    vp = sp.expand(v.subs(sub))
    # full inner pole as polynomial check (X -> 1), Dk powers
    print('inner pole has Dk powers:', sp.Poly(sp.expand(vp.subs(X, 1) * Dk**6), Dk).degree())
    # outer with sigma = 1 (keep (-k^2)^-ep) and with sigma = 0
    for sg in (1, 0):
        o = do_outer(vp, t['s'], sg)
        c = run.colf(t['col'], lambda N: N / 2)
        r = run.finish({1: 0, 2: 0, (2 if sg else 1): c * o}, 4 * ep) if False else None
        S = laurent_eval(sp.expand(c * o), 2)
        print(n, 'sigma', sg, {k: sp.factor(v_ / 4) for k, v_ in S.items() if k <= -1})
