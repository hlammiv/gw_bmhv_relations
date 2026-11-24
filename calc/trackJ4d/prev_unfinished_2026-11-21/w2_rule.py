#!/usr/bin/env python3
"""Track J4d, w2: the subtracted mode rule R_j at three loops, abelian fermion Ward violation.

  [0] regression: one loop c_f, two-loop Y^4 groups (no dressing) against calc/trackJ4c (g1)
  [1] two loops, Y^2 TrY^2: one-loop graph with the photon dressed by Pi_R (calibrates the dressing)
  [2] three loops, Y^4 TrY^2: the two-loop graphs (rainbow, crossed) with one photon dressed by Pi_R, every site;
      finite-counterterm groups (c_f^(1) in the dressed one-loop graph, c_f^(2) in the one-loop graph); the
      no-site terms T1 = c_f^(1) F_mis (dressed photon) and T2 = own violation of the two-loop counterterms
      (-i x^(2) gbar in the one-loop graph), computed directly in d dimensions
  [3] three loops, Y^2 (TrY^2)^2: one-loop graph with the photon dressed twice (chain), no other graphs
Output: per group c_j (coefficient of s^{-j eps}), soft regions (s^{-j eps}(-p^2)^{-j' eps}), rule and literal x.
Usage: python3 -I w2_rule.py [part ...]   (parts 0 1 2 3; default all).  Results also in fw/w2_<part>.txt
"""
import os, sys, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tl_lib import *
from tl_lib import _sym
import dress

T0 = time.time()
def say(*a): print(*a, flush=True)
parts = sys.argv[1:] or ['0', '1', '2R', '2X', '2F', 'sum2', '3']

K_, L_ = (1, 0, 0), (0, 1, 0)
PK, PKL, PL = (1, 0, 1), (1, 1, 1), (0, 1, 1)
FW = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fw')

def insertions(items):
    out = []
    for i, it in enumerate(items):
        if it[0] == 'S':
            out.append((it[1], items[:i] + [('I', it[1])] + items[i + 1:]))
    return out

def proj_x(v1, v2):
    return sp.expand((4*v1 - v2)/3), sp.expand(4*(v2 - v1)/3)

R = dress.renormalised()
P1R, P2R = R['P1'], R['P2']
say('[dressing] Pi_R: K1 = %s, K2 = %s, cg = %s (own bubble; equals the calc/trackM3 closed form)' % (R['K1'], R['K2'], R['cg']))

def group(chains, glines, coef, msite, exm, label, lowcheck=True):
    T = build(chains, glines, {}, coef, ['P1', 'P2'])
    _, mom = reroute_map(msite)
    exr = tuple(int(x) for x in mom(exm)) if exm is not None else None
    t1 = reroute([Term(t.c/(16*I), t.num, t.dens) for t in T['P1']], msite)
    t2 = reroute([Term(t.c/(4*I), t.num, t.dens) for t in T['P2']], msite)
    h = hard_g(t1, 0, exr)
    s1 = soft_g(t1, 0, exr); s2 = soft_g(t2, 2, exr)
    rule = lemma(h['c']); lit = lemma(h['c'], 'literal')
    out = dict(label=label, c=h['c'], rule=rule, lit=lit, soft=[], softx=0, softy=0, softlit=0)
    say('  %-34s' % label)
    h['c'] = {j: subs_norm(v) for j, v in h['c'].items()}
    out['c'] = h['c']
    for j in sorted(h['c']):
        say('      c_%d = %s' % (j, nice(z4red(h['c'][j]))))
    pl = {k: sp.factor(v) for k, v in coeffs(sum(h['c'].values()), -4, -1).items() if v != 0}
    say('      poles of sum_j c_j: %s ; delta residues %s' % (pl, [dict((j, sp.factor(v)) for j, v in D_.items() if v != 0) for D_ in h['dres']]))
    say('      hard: rule x = %s' % nice(rule))
    say('            literal = %s' % nice(lit))
    for al in sorted(set(s1) | set(s2)):
        v1d, low1 = s1.get(al, ({}, {})); v2d, low2 = s2.get(al, ({}, {}))
        keys = sorted(set(v1d) | set(v2d))
        for key in keys:
            jo, js = key
            a1 = subs_norm(v1d.get(key, 0)); a2 = subs_norm(sp.expand(v2d.get(key, 0)/pp))
            xs, ys = proj_x(a1, a2)
            w = sp.Rational(1, 1 + jo)
            xr = with_L(mul(NORM, -w*xs), js); yr = with_L(mul(NORM, -w*ys), js)
            xl = with_L(mul(NORM, -xs), js)
            out['softx'] += xr; out['softy'] += yr; out['softlit'] += xl
            out['soft'].append((al, jo, js, xs, ys))
            say('      soft alpha=%s, s^{-%d eps} (-p^2)^{-%d eps}: coefficient x = %s, y = %s -> rule x = %s, y = %s' % (
                al, jo, js, nice(xs), nice(ys), nice(xr), nice(yr)))
        lows = [(k_, sp.factor(fin(v))) for k_, v in list(low1.items()) + list(low2.items())]
        if lows:
            say('      lower-power soft pieces (must vanish):', [(k_, v) for k_, v in lows if v != 0] or 'all zero')
    out['x'] = trunc(rule + out['softx']); out['y'] = out['softy']
    out['xlit'] = trunc(lit + out['softlit'])
    say('      group total: rule x = %s ; y = %s ; (%.0fs)' % (nice(out['x']), nice(out['y']), time.time() - T0))
    return out

def direct_noside(chains, glines, coef, exm, label):
    T = build(chains, glines, {}, coef, ['P1', 'P2'])
    v1 = direct_one_g([Term(t.c/(16*I), t.num, t.dens) for t in T['P1']], exm)
    v2 = direct_one_g([Term(t.c/(4*I*pp), t.num, t.dens) for t in T['P2']], exm)
    x = 0; y = 0
    for js in sorted(set(v1) | set(v2)):
        xs, ys = proj_x(subs_norm(v1.get(js, 0)), subs_norm(v2.get(js, 0)))
        x += with_L(xs, js); y += with_L(ys, js)
    say('  %-34s direct d-dim: x = %s ; y = %s' % (label, nice(x), nice(y)))
    return dict(label=label, x=trunc(x), y=trunc(y), xlit=trunc(x))

def save(name, rows, append=False):
    with open(os.path.join(FW, 'w2_%s.txt' % name), 'a' if append else 'w') as f:
        for r in rows:
            o = {k: str(v) for k, v in r.items() if k in ('label', 'x', 'y', 'xlit', 'rule', 'lit')}
            if 'c' in r:
                o['c'] = {str(j): str(v) for j, v in r['c'].items()}
                o['soft'] = [[str(a) for a in t] for t in r['soft']]
            f.write(json.dumps(o) + '\n')

one = [('V', 'a1'), ('S', PK), ('V', 'a2')]
gl1 = [(('f', 'a1'), ('f', 'a2'), gauge(K_))]
gl1d = [(('f', 'a1'), ('f', 'a2'), dress.dressed_options(K_, P1R, P2R, 1))]
gl1dd = [(('f', 'a1'), ('f', 'a2'), dress.dressed_options(K_, P1R, P2R, 2))]
graphs = {
 'rainbow': [('V', 'a1'), ('S', PK), ('V', 'a3'), ('S', PKL), ('V', 'a4'), ('S', PK), ('V', 'a2')],
 'crossed': [('V', 'a1'), ('S', PK), ('V', 'a3'), ('S', PKL), ('V', 'a2'), ('S', PL), ('V', 'a4')],
}
cf1 = (5 + xi)/6
x2_tgt = (153 + 4*xi + 3*xi**2)/(720*eps) + (471*xi**2 - 92*xi + 1221)/43200

# ------------------------------------------------------------------------------------------------ [0]
if '0' in parts:
    say('\n[0] regression against calc/trackJ4c/g1 (no dressing)')
    x1 = 0
    for m, ch in insertions(one):
        r = group([(1, ch, False)], gl1, I, m, None, 'one loop, site %s' % (m,))
        x1 += r['x']
    say('  one-loop x^(1) =', nice(x1), ' [J4c: (5+xi)/6]')
    tot = 0; rows = []
    for gname, items in graphs.items():
        gl = [(('f', 'a1'), ('f', 'a2'), gauge(K_)), (('f', 'a3'), ('f', 'a4'), gauge(L_))]
        for m, ch in insertions(items):
            r = group([(1, ch, False)], gl, I**2, m, None, '%s site %s' % (gname, m)); rows.append(r)
            tot += r['x']
    fct = [('V', 'a1'), ('S', PK), ('K', PK, cf1), ('S', PK), ('V', 'a2')]
    for i, it in enumerate(fct):
        if it[0] == 'S':
            r = group([(1, fct[:i] + [('I', it[1])] + fct[i + 1:], False)], gl1, I, it[1], None, 'c_f F_def site %d' % i)
            tot += r['x']; rows.append(r)
    r = direct_noside([(1, [('V', 'a1'), ('S', PK), ('M', cf1), ('S', PK), ('V', 'a2')], False)], gl1, I, None, 'c_f F_mis')
    tot += r['x']; rows.append(r)
    t4 = -xi*(17 + 3*xi)/(24*eps) - (3*xi**2 + 519*xi + 4558)/1440
    say('  Y^4 total x =', nice(tot), ' ; Paper II - this =', sp.simplify(fin(t4 - tot)))
    save('0', rows)

# ------------------------------------------------------------------------------------------------ [1]
x2val = None
if '1' in parts or '2F' in parts:
    say('\n[1] two loops, Y^2 TrY^2: one-loop graph with the photon dressed by Pi_R')
    x2 = 0; rows = []
    for m, ch in insertions(one):
        r = group([(1, ch, False)], gl1d, I, m, K_, 'dressed one loop, site %s' % (m,)); rows.append(r)
        x2 += r['x']
    say('  x^(2)[Y^2 TrY^2] =', nice(x2, 1))
    say('  Paper II - this (through eps^0) =', sp.simplify(fin(x2_tgt - x2)))
    x2val = sp.expand(pole_part(x2) + fin(x2).coeff(eps, 0))
    say('  two-loop counterterm own violation used below: x2 = pole + finite =', nice(x2val))
    save('1', rows)

# ------------------------------------------------------------------------------------------------ [2]
def load(name):
    rows = []
    for ln in open(os.path.join(FW, 'w2_%s.txt' % name)):
        r = json.loads(ln)
        rows.append({k: (sp.sympify(v, locals={'epsilon': eps, 'xi': xi, 'L': Lp}) if k not in ('label', 'c', 'soft') else v) for k, v in r.items()})
    return rows

if '2R' in parts or '2X' in parts:
    gsel = {'2R': 'rainbow', '2X': 'crossed'}
    for pt in ('2R', '2X'):
        if pt not in parts: continue
        say('\n[%s] three loops, Y^4 TrY^2, %s graphs' % (pt, gsel[pt]))
        items = graphs[gsel[pt]]
        gname = gsel[pt]
        fn = os.path.join(FW, 'w2_%s.txt' % pt)
        done = set(json.loads(ln)['label'] for ln in open(fn)) if os.path.exists(fn) else set()
        for dname, dm in (('k', K_), ('l', L_)):
            gk = dress.dressed_options(K_, P1R, P2R, 1) if dname == 'k' else gauge(K_)
            gl_ = dress.dressed_options(L_, P1R, P2R, 1) if dname == 'l' else gauge(L_)
            gl = [(('f', 'a1'), ('f', 'a2'), gk), (('f', 'a3'), ('f', 'a4'), gl_)]
            for si, (m, ch) in enumerate(insertions(items)):
                lab = '%s_%s_s%d' % (gname[0].upper(), dname, si + 1)
                if lab in done:
                    say('  %s: already in %s, skipped' % (lab, fn)); continue
                save(pt, [group([(1, ch, False)], gl, I**2, m, dm, lab)], append=True)

if '2F' in parts:
    say('\n[2F] three loops, Y^4 TrY^2: finite-counterterm groups and no-site terms')
    rows = []
    fct = [('V', 'a1'), ('S', PK), ('K', PK, cf1), ('S', PK), ('V', 'a2')]
    for i, it in enumerate(fct):
        if it[0] == 'S':
            rows.append(group([(1, fct[:i] + [('I', it[1])] + fct[i + 1:], False)], gl1d, I, it[1], K_,
                              'c_f^(1) kinetic, dressed photon, site %d' % i))
    cf2 = fin(x2val).coeff(eps, 0)
    fct2 = [('V', 'a1'), ('S', PK), ('K', PK, cf2), ('S', PK), ('V', 'a2')]
    for i, it in enumerate(fct2):
        if it[0] == 'S':
            rows.append(group([(1, fct2[:i] + [('I', it[1])] + fct2[i + 1:], False)], gl1, I, it[1], None,
                              'c_f^(2) kinetic, tree photon, site %d' % i))
    # no-site terms
    rows.append(direct_noside([(1, [('V', 'a1'), ('S', PK), ('M', cf1), ('S', PK), ('V', 'a2')], False)], gl1d, I, K_,
                              'T1: c_f^(1) F_mis, dressed photon'))
    rows.append(direct_noside([(1, [('V', 'a1'), ('S', PK), ('M', x2val), ('S', PK), ('V', 'a2')], False)], gl1, I, None,
                              'T2: own violation -i x^(2) gbar'))
    save('2F', rows)

if 'sum2' in parts:
    rows = load('2R') + load('2X') + load('2F')
    say('\n[sum2] three loops, Y^4 TrY^2: groups')
    for r in rows:
        say('  %-44s rule x = %s ; y = %s' % (r['label'], nice(z4red(r['x'])), nice(r['y'])))
    X = trunc(sum(r['x'] for r in rows)); Y = trunc(sum(r['y'] for r in rows)); XL = trunc(sum(r['xlit'] for r in rows))
    say('\n  x^(3)[Y^4 TrY^2] rule total =', nice(z4red(X)))
    say('  y total =', nice(Y))
    say('  literal recipe total =', nice(z4red(XL)))
    say('  rule - literal =', nice(z4red(X - XL)))

# ------------------------------------------------------------------------------------------------ [3]
if '3' in parts:
    say('\n[3] three loops, Y^2 (TrY^2)^2: photon dressed twice')
    x3 = 0; rows = []
    for m, ch in insertions(one):
        r = group([(1, ch, False)], gl1dd, I, m, K_, 'doubly dressed one loop, site %s' % (m,)); rows.append(r)
        x3 += r['x']
    say('  x^(3)[Y^2 (TrY^2)^2] rule =', nice(z4red(x3)))
    save('3', rows)
say('done in %.0fs' % (time.time() - T0))
