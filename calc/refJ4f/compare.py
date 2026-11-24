"""Referee J4f: compare referee values (fw/st_<XI>/) with the worker's value records (read as JSON text only)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import rp
from rp import ep, xi, L, trunc

XI = rp.XI
ST = os.path.join(rp.FW, 'st_%s' % XI)
loc = {'ep': ep, 'xi': xi, 'L': L, 'I': sp.I, 'z2': rp.z2, 'z3': rp.z3, 'z4': rp.z4, 'z5': rp.z5,
       'zeta2': rp.z2, 'zeta3': rp.z3}
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'trackJ4f')
wr = json.load(open(os.path.join(W, 'y6_rule_values.json')))
wd = json.load(open(os.path.join(W, 'y6_direct_xi1_values.json'))) if XI == '1' else {}
def S(s): return sp.sympify(s, locals=loc)
def sub(e): return e if XI == 'xi' else e.subs(xi, int(XI))
graphs = ['g021435', 'g021534', 'g031425', 'g031524', 'g041235', 'g041325', 'g041523', 'g051234', 'g051324', 'g051423']
nd = nr = nh = 0; tot = 0; bad = []
for g in graphs:
    for s in range(5):
        k = '%s s%d' % (g, s)
        fn = os.path.join(ST, 'dir_%s_s%d.json' % (g, s))
        if not os.path.exists(fn): continue
        tot += 1
        d = {a: S(b) for a, b in json.load(open(fn)).items()}
        dx, dy = trunc(d['x'], 0), trunc(d['y'], 0)
        line = k
        if k in wr:
            ex = sp.simplify(dx - trunc(sub(S(wr[k]['x'])), 0)); ey = sp.simplify(dy - trunc(sub(S(wr[k]['y'])), 0))
            line += ' | ref direct - worker rule: x %s y %s' % (ex, ey); nr += (ex == 0 and ey == 0)
            if ex != 0 or ey != 0: bad.append(k)
        if k in wd:
            ex = sp.simplify(dx - trunc(S(wd[k]['x']), 0)); ey = sp.simplify(dy - trunc(S(wd[k]['y']), 0))
            line += ' | - worker direct: x %s y %s' % (ex, ey); nd += (ex == 0 and ey == 0)
        fr = os.path.join(ST, 'rule_%s_s%d.json' % (g, s))
        if os.path.exists(fr):
            rr = {a: S(b) for a, b in json.load(open(fr)).items()}
            eh = sp.simplify(trunc(rr['x'], 0) - dx)
            line += ' | ref rule(hard) - ref direct: %s (H2 hard-only %s)' % (sp.factor(eh), rr['h2'])
            nh += (eh == 0)
        print(line)
print('groups compared: %d ; ref direct = worker rule: %d ; = worker direct: %d ; ref rule(hard only) = ref direct: %d' % (tot, nr, nd, nh))
print('differing from worker rule:', bad)
