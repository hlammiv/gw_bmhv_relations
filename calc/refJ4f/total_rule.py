"""Referee J4f: x[Y^6] from the referee's rule (hard + soft, all 50 groups) + the c_f/x^(2) terms; and, when
present, from the referee's direct groups.  Compared with Paper II (xi = 1) and the worker's general-xi formula.
Also compares each rule group with the referee direct group and the worker's rule value (JSON read as data)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import rp
from rp import ep, xi, L, trunc

XI = rp.XI
ST = os.path.join(rp.FW, 'st_%s' % XI)
loc = {'ep': ep, 'xi': xi, 'L': L, 'I': sp.I, 'z2': rp.z2, 'z3': rp.z3}
S = lambda s: sp.sympify(s, locals=loc)
def ld(nm):
    fn = os.path.join(ST, nm + '.json')
    return {k: S(v) for k, v in json.load(open(fn)).items()} if os.path.exists(fn) else None
def sub(e): return e if XI == 'xi' else e.subs(xi, int(XI))
def show(e, lo=-3, hi=0):
    e = sp.expand(e)
    return ' + '.join('(%s)*ep^%d' % (sp.factor(e.coeff(ep, k)), k) for k in range(lo, hi + 1) if e.coeff(ep, k) != 0) or '0'
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'trackJ4f', 'y6_rule_values.json')
wr = json.load(open(W))
graphs = ['g021435', 'g021534', 'g031425', 'g031524', 'g041235', 'g041325', 'g041523', 'g051234', 'g051324', 'g051423']
R = [0, 0]; D = [0, 0]; nR = nD = 0; nh2 = 0; nsoft = 0; ngs = 0
eqD = eqW = 0
for g in graphs:
    for s in range(5):
        k = '%s s%d' % (g, s)
        r = ld('rulefull_%s_s%d' % (g, s)); d = ld('dir_%s_s%d' % (g, s))
        line = k
        if r:
            nR += 1; R[0] += r['x']; R[1] += r['y']; nh2 += bool(r['h2']); nsoft += int(r['nsoft']); ngs += int(r['nsoft']) > 0
            ew = sp.simplify(trunc(r['x'] - sub(S(wr[k]['x'])), 0)), sp.simplify(trunc(r['y'] - sub(S(wr[k]['y'])), 0))
            eqW += ew == (0, 0)
            line += ' | rule-worker rule: %s %s | H2 %s soft %s' % (ew[0], ew[1], r['h2'], r['nsoft'])
        if d:
            nD += 1; D[0] += d['x']; D[1] += d['y']
            if r:
                ed = sp.simplify(trunc(r['x'] - d['x'], 0)), sp.simplify(trunc(r['y'] - d['y'], 0))
                eqD += ed == (0, 0)
                line += ' | rule-direct: %s %s' % ed
        print(line)
print('rule groups %d (H2 pole-free incl. soft: %d; soft regions %d in %d groups); = worker rule: %d; direct groups %d, rule = direct: %d' % (nR, nh2, nsoft, ngs, eqW, nD, eqD))
o = ld('others')
ox = sum(v for k, v in o.items() if k.endswith('|x')); oy = sum(v for k, v in o.items() if k.endswith('|y'))
wx = sp.Integer(0)
X = xi
wtot = (X**2*(2*X + 13)/(45*ep) * (1/ep) + (-397*X**3 + 11477*X**2 + 114920*X + 16200)/(32400*ep)
        + (1413711*X**3 - 82046861*X**2 - 319658765*X + 5868691915)/sp.Integer(381024000)
        + rp.z3*(-507*X**3 + 41603*X**2 + 360491*X + 735213)/sp.Integer(176400))
for nm, A, n in (('rule', R, nR), ('direct', D, nD)):
    if n < 50: print('%s: only %d groups' % (nm, n)); continue
    tx = sp.expand(A[0] + ox); ty = sp.expand(A[1] + oy)
    print('TOTAL (%s) x[Y^6] = %s ; y = %s' % (nm, show(tx), sp.simplify(ty)))
    print('   minus worker general-xi formula: %s' % sp.simplify(tx - sub(wtot)))
    if XI in ('1', 'xi'):
        tgt = sp.Rational(1, 3)/ep**2 + sp.Rational(79, 18)/ep + sp.Rational(775, 54) + sp.Rational(58, 9)*rp.z3
        print('   at xi=1 minus Paper II: %s' % sp.simplify((tx if XI == '1' else tx.subs(xi, 1)) - tgt))
