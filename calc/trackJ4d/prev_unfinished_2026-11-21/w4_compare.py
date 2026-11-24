#!/usr/bin/env python3
"""Track J4d, w4: rule (w2_rule.py, fw/w2_*.txt) versus direct Forcer (d1_direct.py, fw/d1_*_groups_d*.json),
group by group and in total; literal recipe for comparison.  No integrals here."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from tl_lib import eps, xi, Lp, nice, fin, z4red, z2, z3, z4, z5

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
depth = sys.argv[1] if len(sys.argv) > 1 else '5'
LOC = {'epsilon': eps, 'xi': xi, 'L': Lp, 'z2': z2, 'z3': z3, 'z4': z4, 'z5': z5}

def load_rule(name):
    rows = []
    for ln in open(os.path.join(FW, 'w2_%s.txt' % name)):
        r = json.loads(ln)
        rows.append({k: (sp.sympify(v, locals=LOC) if k not in ('label', 'c', 'soft') else v) for k, v in r.items()})
    return rows

def load_direct(part):
    D = json.load(open(os.path.join(FW, 'd1_%s_groups_d%s.json' % (part, depth))))
    return {k: (sp.sympify(v[0], locals=LOC), sp.sympify(v[1], locals=LOC)) for k, v in D.items()}

def dlabel(lab):
    if lab.startswith('C_'): return 'X_' + lab[2:]
    if lab.startswith('c_f^(1)'): return 'O1f_s' + lab[-1]
    if lab.startswith('c_f^(2)'): return 'O2f_s' + lab[-1]
    if lab.startswith('T1'): return 'T1'
    if lab.startswith('T2'): return 'T2'
    return lab

def compare(rows, D, title):
    print('==== %s' % title)
    tot = {'rule': 0, 'lit': 0, 'dir': 0, 'ydir': 0, 'yrule': 0}
    allok = True
    for r in rows:
        dl = dlabel(r['label'])
        xd, yd = D[dl]
        diff = sp.simplify(z4red(fin(r['x'] - xd)))
        dy = sp.simplify(z4red(fin(r['y'] - yd)))
        allok &= (diff == 0 and dy == 0)
        print('  %-44s rule - direct: x %s, y %s' % (r['label'], diff, dy))
        print('  %-44s   direct x = %s' % ('', nice(z4red(xd))))
        tot['rule'] += r['x']; tot['lit'] += r['xlit']; tot['dir'] += xd; tot['ydir'] += yd; tot['yrule'] += r['y']
    print('  TOTAL rule   x =', nice(z4red(tot['rule'])), ' ; y =', nice(z4red(tot['yrule'])))
    print('  TOTAL direct x =', nice(z4red(tot['dir'])), ' ; y =', nice(z4red(tot['ydir'])))
    print('  rule - direct (total) =', sp.simplify(z4red(fin(tot['rule'] - tot['dir']))), '; every group agrees:', allok)
    print('  literal recipe (weight 1) total x =', nice(z4red(tot['lit'])))
    print('  direct - literal =', nice(z4red(tot['dir'] - tot['lit'])))
    return tot

if __name__ == '__main__':
    have = lambda f: os.path.exists(os.path.join(FW, f))
    if have('w2_2R.txt') and have('w2_2X.txt') and have('w2_2F.txt') and have('d1_Y4T2_groups_d%s.json' % depth):
        rows = load_rule('2R') + load_rule('2X') + load_rule('2F')
        compare(rows, load_direct('Y4T2'), 'three loops, Y^4 TrY^2 (units a^3 Y^4 TrY^2)')
    if have('w2_3.txt') and have('d1_Y2T22_groups_d%s.json' % depth):
        rows = load_rule('3')
        D = load_direct('Y2T22')
        print('==== three loops, Y^2 (TrY^2)^2')
        xr = sum(r['x'] for r in rows); xl = sum(r['xlit'] for r in rows)
        xd = D['Y2T22'][0]
        print('  rule   x =', nice(z4red(xr)))
        print('  direct x =', nice(z4red(xd)), ' ; y =', nice(D['Y2T22'][1]))
        print('  rule - direct =', sp.simplify(z4red(fin(xr - xd))))
        print('  literal x =', nice(z4red(xl)), ' ; direct - literal =', nice(z4red(xd - xl)))
