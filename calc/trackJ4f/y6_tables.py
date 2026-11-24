#!/usr/bin/env python3
"""Track J4f, y6_tables: per-group structure and values (no FORM): forests, overlapping restricted subgraph
pairs, kite (genuine two-loop) inner parts of the hard region, soft regions, x and y at xi = 1; LaTeX rows."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from y6_terms import *
LOC = {'ep': ep, 'xi': xi, 'L': Lp, **{z.name: z for z in Z.values()}}
R = json.load(open(os.path.join(FW, 'y6_rule.json')))
D1 = {}
for g in [gname(D) for D in chord_diagrams(3)]:
    f = os.path.join(FW, 'direct_%s_xi1.json' % g)
    if os.path.exists(f): D1.update(json.load(open(f)))
DG = {}
for g in [gname(D) for D in chord_diagrams(3)]:
    f = os.path.join(FW, 'direct_%s.json' % g)
    if os.path.exists(f): DG.update(json.load(open(f)))


def texser(e):
    e = sp.expand(e); parts = []
    for k, suf in ((-2, '/\\eps^2'), (-1, '/\\eps'), (0, '')):
        c = sp.expand(e.coeff(ep, k))
        if c == 0: continue
        t = sp.latex(c).replace('z_{3}', '\\zeta_3').replace('z_{2}', '\\zeta_2')
        if suf and len(sp.Add.make_args(c)) > 1: t = '(' + t + ')'
        parts.append(t + suf)
    out = ' + '.join(parts) if parts else '0'
    return out.replace('+ -', '- ')


def overlapping(subs):
    n = 0
    for i in range(len(subs)):
        for j in range(i + 1, len(subs)):
            a, b = subs[i][:2]; c, d = subs[j][:2]
            nested = (a <= c and d <= b) or (c <= a and b <= d)
            disj = b < c or d < a
            if not nested and not disj: n += 1
    return n


def kite(Tm):
    loops, seg, phm = momenta(Tm, 'rule')
    if len(loops) != 2: return False
    g = forcer_graph(Tm, 'rule', seg, phm, loops)
    if g is None: return False
    lab, vx, labmom, ex = g
    # endpoints of every Forcer line from the vx list; a kite has no two lines joining the same pair of vertices
    ends = {}
    for iv, v in enumerate(vx):
        for m in v[3:-1].split(','):
            nm = m.lstrip('-')
            if nm == 'Q': continue
            ends.setdefault(nm, []).append(iv)
    pairs = [tuple(sorted(e)) for e in ends.values()]
    return len(pairs) == len(set(pairs))


tot = dict(groups=0, overl=0, kites=0, soft=0)
rows = []
for T in A_groups():
    subs = subgraphs(T)
    ov = overlapping(subs)
    fts = forest_terms(T)
    nk = sum(kite(Tm) for Tm in fts)
    r = R[T.name]
    x1 = ser(sp.expand(sp.sympify(r['x'], locals=LOC).subs(xi, 1)), 0)
    y1 = ser(sp.expand(sp.sympify(r['y'], locals=LOC).subs(xi, 1)), 0)
    dchk = ''
    if T.name in D1:
        dx = ser(sp.expand(sp.sympify(D1[T.name]['x'], locals=LOC) - x1), 0)
        dy = ser(sp.expand(sp.sympify(D1[T.name]['y'], locals=LOC) - y1), 0)
        dchk = 'D1 ok' if (sp.simplify(dx) == 0 and sp.simplify(dy) == 0) else 'D1 DIFF'
    if T.name in DG:
        dx = ser(sp.expand(sp.sympify(DG[T.name]['x'], locals=LOC) - sp.sympify(r['x'], locals=LOC)), 0)
        dy = ser(sp.expand(sp.sympify(DG[T.name]['y'], locals=LOC) - sp.sympify(r['y'], locals=LOC)), 0)
        dchk += ' DG ok' if (sp.simplify(dx) == 0 and sp.simplify(dy) == 0) else ' DG DIFF'
    tot['groups'] += 1; tot['overl'] += (ov > 0); tot['kites'] += (nk > 0); tot['soft'] += (len(r['softs']) > 0)
    say('%-12s subgraphs %d (overlapping pairs %d)  forest terms %d  kite inner parts %d  soft regions %d  H2 %s  %s' % (
        T.name, len(subs), ov, len(fts), nk, len(r['softs']), sp.sympify(r['H2']) == 0, dchk))
    say('             xi=1: x = %s ; y = %s' % (nice(x1), nice(y1)))
    rows.append('%s & %d & %d & %d & %d & $%s$ & $%s$\\\\' % (T.name.replace(' ', '\\,'), len(subs), ov, nk, len(r['softs']),
                texser(x1), texser(y1)))
say('groups with overlapping restricted subgraphs: %(overl)d; with a kite inner part: %(kites)d; with soft regions: %(soft)d (of %(groups)d)' % tot)
open(os.path.join(FW, 'y6_rows.tex'), 'w').write('\n'.join(rows) + '\n')
