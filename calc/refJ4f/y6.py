"""Referee J4f: x[Y^6] at three loops, own code.
Usage (RJ_XI=1 or xi):
  python3 -I y6.py group <graph> <site>     direct group (graph with site, forests avoiding the site), d-dim at p != 0
  python3 -I y6.py rule <graph> <site>      the same group by the rule (hard region only) + (H2) check
  python3 -I y6.py others                   B, B', M1, F2, T2 (c_f^(1), c_f^(2), x^(2) terms)
  python3 -I y6.py total                    sum of all stored pieces, against Paper II (xi = 1)
  python3 -I y6.py list                     graphs, subgraphs, overlaps
Needs fw/two_<XI>.json from val2.py (cf1, x2)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import rp, gr
from rp import ep, xi, L, I, trunc, say

ST = os.path.join(rp.FW, 'st_%s' % rp.XI); os.makedirs(ST, exist_ok=True)
loc = {'ep': ep, 'xi': xi, 'L': L, 'I': I, 'z2': rp.z2, 'z3': rp.z3, 'z4': rp.z4, 'z5': rp.z5}


def show(e, lo=-3, hi=0):
    e = sp.expand(e)
    return ' + '.join('(%s)*ep^%d' % (sp.factor(e.coeff(ep, k)), k) for k in range(lo, hi + 1) if e.coeff(ep, k) != 0) or '0'


def save(nm, d): json.dump({k: str(v) for k, v in d.items()}, open(os.path.join(ST, nm + '.json'), 'w'), indent=1)
def load(nm): return {k: sp.sympify(v, locals=loc) for k, v in json.load(open(os.path.join(ST, nm + '.json'))).items()}


two = json.load(open(os.path.join(rp.FW, 'two_%s.json' % rp.XI)))
cf1 = sp.sympify(two['cf1'], locals=loc); x2 = sp.sympify(two['x2'], locals=loc)
x2t = trunc(x2, 0); cf2 = sp.expand(x2).coeff(ep, 0)
gr.COEF.update({'cf1': I*cf1, 'mcf1': -I*cf1, 'cf2': I*cf2, 'mx2': -I*x2t})
G3 = dict(gr.graphs(3)); G2 = dict(gr.graphs(2))


def overlaps(segs):
    n = 0
    for i, (a, b, _) in enumerate(segs):
        for (c, d, _) in segs[i + 1:]:
            if not (b < c or d < a or (a <= c and d <= b) or (c <= a and b <= d)): n += 1
    return n


if __name__ == '__main__':
    w = sys.argv[1]
    if w == 'list':
        for g, nodes in G3.items():
            for s in range(5):
                segs = gr.segments(nodes, site_prop=s)
                say(g, 's%d' % s, 'subgraphs', [(a, b, k) for a, b, k in segs], 'overlapping pairs', overlaps(segs))
    elif w == 'group':
        g, s = sys.argv[2], int(sys.argv[3])
        x, y, segs, info = gr.group(G3[g], s, '%s s%d' % (g, s))
        say('%s s%d direct: x = %s ; y = %s' % (g, s, show(x), show(y)))
        say('   subgraphs avoiding the site:', [(a, b, k) for a, b, k in segs], 'overlapping pairs:', overlaps(segs), 'forest terms:', info)
        save('dir_%s_s%d' % (g, s), {'x': x, 'y': y})
    elif w == 'rule':
        g, s = sys.argv[2], int(sys.argv[3])
        x, cs = gr.rule_group(G3[g], s, '%s s%d' % (g, s))
        h2 = rp.h2_check(cs)
        say('%s s%d rule (hard): x = %s ; (H2) large-s form pole-free: %s' % (g, s, show(x), h2))
        for j, c in sorted(cs.items()): say('    c_%d = %s' % (j, show(c)))
        d = {'x': x, 'h2': h2}
        d.update({'c%d' % j: c for j, c in cs.items()})
        save('rule_%s_s%d' % (g, s), d)
    elif w == 'others':
        res = {}
        def add(nm, x, y):
            say('  %-14s x = %s ; y = %s' % (nm, show(x), show(y))); res[nm] = (x, y)
        # B: c_f^(1) on each internal line of the two-loop graphs, sites on the four props
        for g, nodes in G2.items():
            for pos in range(3):
                nn = nodes[:pos + 1] + [('SL', 'cf1')] + nodes[pos + 1:]
                for s in range(4):
                    x, y = gr.group(nn, s, 'B %s cf@%d s%d' % (g, pos, s))[:2]
                    add('B %s cf%d s%d' % (g, pos, s), x, y)
        one = [('V', 'a'), ('V', 'a')]
        # B': two c_f^(1) in the one-loop graph
        nn = [('V', 'a'), ('SL', 'cf1'), ('SL', 'cf1'), ('V', 'a')]
        for s in range(3):
            x, y = gr.group(nn, s, "B' s%d" % s)[:2]; add("B' s%d" % s, x, y)
        # M1: missing vertex of c_f^(1) in the two-loop graphs (forests avoiding it) and in the one-loop graph with c_f
        for g, nodes in G2.items():
            for pos in range(3):
                nn = nodes[:pos + 1] + [('MV', 'mcf1')] + nodes[pos + 1:]
                x, y = gr.group(nn, ('node', pos + 1), 'M1 %s @%d' % (g, pos))[:2]
                add('M1 %s mv%d' % (g, pos), x, y)
        for nn, nm in (([('V', 'a'), ('SL', 'cf1'), ('MV', 'mcf1'), ('V', 'a')], 'M1 1l cf,mv'),
                       ([('V', 'a'), ('MV', 'mcf1'), ('SL', 'cf1'), ('V', 'a')], 'M1 1l mv,cf')):
            x, y = gr.group(nn, ('node', [i for i, t in enumerate(nn) if t[0] == 'MV'][0]), nm)[:2]; add(nm, x, y)
        # F2: c_f^(2) kinetic in the one-loop graph
        nn = [('V', 'a'), ('SL', 'cf2'), ('V', 'a')]
        for s in range(2):
            x, y = gr.group(nn, s, 'F2 s%d' % s)[:2]; add('F2 s%d' % s, x, y)
        # T2: own violation of the two-loop counterterms, -i x^(2) gbar^mu (pole + finite part)
        nn = [('V', 'a'), ('MV', 'mx2'), ('V', 'a')]
        x, y = gr.group(nn, ('node', 1), 'T2', acc=0)[:2]; add('T2', x, y)
        cls = {}
        for k, (x, y) in res.items():
            c = k.split()[0]
            cls.setdefault(c, [0, 0]); cls[c][0] += x; cls[c][1] += y
        for c, (x, y) in cls.items(): say('CLASS %-3s x = %s ; y = %s' % (c, show(x), show(y)))
        save('others', {('%s|x' % k): v[0] for k, v in res.items()} | {('%s|y' % k): v[1] for k, v in res.items()})
    elif w == 'total':
        X = Y = 0; missing = []
        A = [0, 0]
        for g in G3:
            for s in range(5):
                fn = os.path.join(ST, 'dir_%s_s%d.json' % (g, s))
                if not os.path.exists(fn): missing.append((g, s)); continue
                d = load('dir_%s_s%d' % (g, s)); A[0] += d['x']; A[1] += d['y']
        say('A groups (direct, %d of 50): x = %s ; y = %s' % (50 - len(missing), show(A[0]), show(A[1])))
        o = load('others')
        ox = sum(v for k, v in o.items() if k.endswith('|x')); oy = sum(v for k, v in o.items() if k.endswith('|y'))
        say('others: x = %s ; y = %s' % (show(ox), show(oy)))
        X = sp.expand(A[0] + ox); Y = sp.expand(A[1] + oy)
        say('TOTAL x[Y^6] = %s ; y = %s' % (show(X), show(Y)))
        if rp.XI == '1':
            tgt = sp.Rational(1, 3)/ep**2 + sp.Rational(79, 18)/ep + sp.Rational(775, 54) + sp.Rational(58, 9)*rp.z3
            say('  minus Paper II (-B/ep^2 - A/ep - F, Y^6 part): %s' % sp.simplify(X - tgt))
        if missing: say('missing groups:', missing)
