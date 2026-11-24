"""Referee J4f validation: one and two loops with the generic forest code (gr.py), direct and rule.
x^(1), K values, the six two-loop groups (direct and by the rule), c_f F_def, F_mis, x^(2)[Y^4] vs Paper II.
Writes fw/two_%XI.json with cf1, x2 (truncated at ep^0) for the three-loop run."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import rp, gr
from rp import ep, xi, L, I, trunc, say

def show(e, lo=-3, hi=0):
    e = sp.expand(e)
    return ' + '.join('(%s)*ep^%d' % (sp.factor(e.coeff(ep, k)), k) for k in range(lo, hi + 1) if e.coeff(ep, k) != 0) or '0'

XV = xi if rp.XI == 'xi' else sp.Integer(int(rp.XI))
one = [('V', 'a'), ('V', 'a')]
x1, y1 = gr.group(one, 0, 'x1', acc=1)[:2]
say('x1 =', show(x1, -1, 1), ' y1 =', show(y1, -1, 1))
cf1 = trunc(x1, 0)
assert sp.simplify(cf1 - (5 + XV)/6) == 0
gr.COEF['cf1'] = I*cf1
gr.COEF['mcf1'] = -I*cf1
say('K(1-loop SE) =', gr.ctv([('V', 'a'), ('V', 'a')], 0, 1, 'S'))
say('K(1-loop vertex) =', gr.ctv([('V', 'a'), ('V', 'b'), ('V', 'a')], 0, 2, ('V', 1)))
tot = [0, 0]
rule_tot = 0
for name, nodes in gr.graphs(2):
    for s in range(3):
        x, y, segs, info = gr.group(nodes, s, '%s s%d' % (name, s))
        say('  %s s%d direct x = %s ; y = %s ; forests %s' % (name, s, show(x, -2, 0), show(y, -2, 0), info))
        tot[0] += x; tot[1] += y
        xr, cs = gr.rule_group(nodes, s, '%s s%d' % (name, s))
        say('      rule (hard only) x = %s ; H2 pole-free: %s ; rule - direct = %s' % (show(xr, -2, 0), rp.h2_check(cs), show(sp.expand(xr - x), -2, 0)))
fdef = [('V', 'a'), ('SL', 'cf1'), ('V', 'a')]
for s in (0, 1):
    x, y = gr.group(fdef, s, 'Fdef s%d' % s)[:2]
    say('  cf Fdef s%d x = %s ; y = %s' % (s, show(x), show(y))); tot[0] += x; tot[1] += y
fmis = [('V', 'a'), ('MV', 'mcf1'), ('V', 'a')]
x, y = gr.group(fmis, ('node', 1), 'Fmis')[:2]
say('  cf Fmis x = %s ; y = %s' % (show(x), show(y))); tot[0] += x; tot[1] += y
tgt = -XV*(17 + 3*XV)/(24*ep) - (3*XV**2 + 519*XV + 4558)/sp.Integer(1440)
say('TOTAL x[Y^4] =', show(tot[0], -2, 0), '; y =', sp.simplify(tot[1]), '; minus Paper II:', sp.simplify(sp.expand(tot[0] - tgt)))
json.dump({'cf1': str(cf1), 'x2': str(sp.expand(tot[0]))}, open(os.path.join(rp.FW, 'two_%s.json' % rp.XI), 'w'))
