import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, run, graphs, integ
from integ import *
ts = graphs.twoloop_A()
tot = 0
for n in (30, 31):
    t = ts[n]
    E = run.run_form(t['form'], 'dbg%d' % n, t['s'])
    v = do_inner(E, 2, 1, t['inner'][1])
    sub = {s_: laurent_rat(PH[s_]).get(-1, 0) / ep for s_ in v.free_symbols if s_ in PH}
    tot += run.colf(t['col'], lambda N: N / 2) * sp.expand(v.subs(sub).subs(X, 1))
t = ts[32]
E = run.run_form(t['form'], 'dbg32', t['s'])
ct = run.colf(t['col'], lambda N: N / 2) * sp.expand(E.subs(sp.Symbol('c3'), 0))
c3 = sp.Symbol('c3')
tot = sp.expand(tot.subs(PP, -1).subs(KBP, (Dq - Dk + 1) / 2)); ct = sp.expand(ct.subs(PP, -1).subs(KBP, (Dq - Dk + 1) / 2))
print('ratio test:', sp.simplify(tot / ct))
print('sum:', sp.factor(tot + ct))
