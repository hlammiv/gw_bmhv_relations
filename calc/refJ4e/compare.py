"""Referee J4e: compare the referee's direct groups, rule (R_i s2, R_o s2), extras and total with
J4d's rule values (calc/trackJ4d/t3_y4t2.out, read as data) and the J4e worker's direct values
(calc/trackJ4e/three.out, extras.out, read as data)."""
import os, sys, re, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
ep, xi, L = sp.symbols('ep xi L')
z2 = sp.Symbol('z2')
HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
LOC = {'ep': ep, 'xi': xi, 'L': L, 'z2': z2, 'zeta2': z2}


def P(s):
    return sp.expand(sp.sympify(s.replace('^', '**'), locals=LOC))


def j4d():
    out = {}; cur = None
    txt = open(os.path.join(HERE, '..', 'trackJ4d', 't3_y4t2.out')).read().split('==== three loops')[1]
    for ln in txt.splitlines():
        m = re.match(r'^  (\S+ s\d)\s+hard c_j: (.*)$', ln)
        if m:
            cur = m.group(1); out[cur] = {'hard': m.group(2)}; continue
        m = re.match(r'^\s+soft-region contribution after the lemma: x = (.*) ; y = (.*)$', ln)
        if m and cur: out[cur]['soft'] = (P(m.group(1)), P(m.group(2)))
        m = re.match(r'^\s+rule x = (.*) ;  y = (.*) ;  xi=7', ln)
        if m and cur: out[cur]['rule'] = (P(m.group(1)), P(m.group(2)))
        m = re.match(r'^  (F1 s1|F1 s3|F2 s1|F2 s3|T1|T2)\s+\(direct\) x = (.*) ; y = (.*)$', ln)
        if m: out[m.group(1)] = {'rule': (P(m.group(2)), P(m.group(3)))}
    return out


def worker():
    out = {}
    for fn in ('three.out', 'extras.out'):
        for ln in open(os.path.join(HERE, '..', 'trackJ4e', fn)):
            m = re.match(r'^  (\S+ s\d|F1 s1|F1 s3|F2 s1|F2 s3|T1|T2)\s+(?:direct )?x = (.*) ; y = (.*)$', ln)
            if m: out[m.group(1)] = (P(m.group(2)), P(m.group(3)))
    return out


def load(nm):
    d = json.load(open(os.path.join(FW, 'st_' + nm + '.json')))
    return {k: [P(v) for v in val] for k, val in d.items()}


def hard_c(s):
    """parse 'c1 = ...; c2 = ...' from J4d"""
    out = {}
    for part in s.split('; c'):
        part = part if part.startswith('c') else 'c' + part
        k, _, v = part.partition(' = ')
        out[k.strip()] = P(v)
    return out


def sh(e, lo=-2, hi=0):
    e = sp.expand(e)
    return ' + '.join('(%s)*ep^%d' % (sp.factor(e.coeff(ep, k)), k) for k in range(lo, hi + 1) if e.coeff(ep, k) != 0) or '0'


if __name__ == '__main__':
    J = j4d(); W = worker()
    names = ['X_l s1', 'X_l s2', 'X_l s3', 'X_k s1', 'X_k s2', 'X_k s3', 'R_i s1', 'R_i s2', 'R_i s3', 'R_o s1', 'R_o s2', 'R_o s3']
    tot = [0, 0]; have_all = True; maxdeg = 0
    for nm in names:
        f = os.path.join(FW, 'st_three_' + nm.replace(' ', '_') + '.json')
        if not os.path.exists(f):
            print('  %-7s (not computed)' % nm); have_all = False; continue
        x, y = load('three_' + nm.replace(' ', '_'))[nm]
        maxdeg = max(maxdeg, sp.Poly(sp.expand(x * ep**3), xi).degree())
        dJ = (sp.simplify(x - J[nm]['rule'][0]), sp.simplify(y - J[nm]['rule'][1]))
        dW = (sp.simplify(x - W[nm][0]), sp.simplify(y - W[nm][1]))
        print('  %-7s referee direct x =' % nm, sh(x)); print('          y =', sh(y))
        print('          minus J4d rule: x %s, y %s ;  minus J4e worker direct: x %s, y %s' % (dJ[0], dJ[1], dW[0], dW[1]))
        tot[0] += x; tot[1] += y
    if os.path.exists(os.path.join(FW, 'st_extras3.json')):
        E = load('extras3')
        for k, (x, y) in E.items():
            dJ = sp.simplify(x - J[k]['rule'][0]); dW = sp.simplify(x - W[k][0])
            print('  %-7s referee x =' % k, sh(x), '; y =', sh(y), ';  -J4d: %s ; -worker: %s' % (dJ, dW))
            tot[0] += x; tot[1] += y
    else:
        have_all = False
    print('  max xi degree in groups:', maxdeg)
    if have_all:
        tx = sp.expand(tot[0])
        tgt = (-xi*(7*xi**2 + 12*xi + 341)/(2160*ep**2) - (9397*xi**3 + 38902*xi**2 + 16231*xi + 543870)/(388800*ep)
               + (96029*xi**3 - 2395885*xi**2 - 4451809*xi - 83968335)/sp.Integer(81648000))
        print('  REFEREE TOTAL x[Y^4 TrY^2] =', sh(tx), '; y =', sp.simplify(tot[1]))
        print('  minus J4d/J4e general-xi total:', sp.simplify(tx - tgt))
        print('  xi=1 minus Paper II (-1/6/ep^2 - 169/108/ep - 10/9):', sp.simplify(tx.subs(xi, 1) + sp.Rational(1, 6)/ep**2 + sp.Rational(169, 108)/ep + sp.Rational(10, 9)))
    # rule side
    f = os.path.join(FW, 'st_rule.json')
    if os.path.exists(f):
        R = json.load(open(f))
        for which, nm in (('Ri', 'R_i s2'), ('Ro', 'R_o s2')):
            r = {k: P(v) for k, v in R[which].items()}
            hc = hard_c(J[nm]['hard'])
            print('  %s RULE (referee): x =' % nm, sh(r['x'])); print('          y =', sh(r['y']))
            print('    hard c1 - J4d c1 (through ep^0):', sp.simplify(sum(sp.expand(r['c1']).coeff(ep, k)*ep**k for k in range(-3, 1)) - hc['c1']))
            print('    hard c2 - J4d c2 (through ep^0):', sp.simplify(sum(sp.expand(r['c2']).coeff(ep, k)*ep**k for k in range(-3, 1)) - hc['c2']))
            print('    soft x - J4d soft x:', sp.simplify(r['xsoft'] - J[nm]['soft'][0]), '; y:', sp.simplify(r['ysoft'] - J[nm]['soft'][1]))
            print('    rule x - J4d rule x:', sp.simplify(r['x'] - J[nm]['rule'][0]), '; y:', sp.simplify(r['y'] - J[nm]['rule'][1]))
            fd = os.path.join(FW, 'st_three_' + nm.replace(' ', '_') + '.json')
            if os.path.exists(fd):
                x, y = load('three_' + nm.replace(' ', '_'))[nm]
                print('    rule (referee) - direct (referee): x', sp.simplify(r['x'] - x), '; y', sp.simplify(r['y'] - y))
            print('    H_eff =', sh(r['Heff'], -2, 1))
        if os.path.exists(os.path.join(FW, 'st_extras3.json')):
            E = load('extras3')
            ri = {k: P(v) for k, v in R['Ri'].items()}; ro = {k: P(v) for k, v in R['Ro'].items()}
            print('  soft(R_o s2) + T1: x', sp.factor(sp.expand(ro['xsoft'] + E['T1'][0])), '; y', sp.simplify(ro['ysoft'] + E['T1'][1]))
            print('  soft(R_i s2) + T2: x', sp.factor(sp.expand(ri['xsoft'] + E['T2'][0])), '; y', sp.simplify(ri['ysoft'] + E['T2'][1]))
