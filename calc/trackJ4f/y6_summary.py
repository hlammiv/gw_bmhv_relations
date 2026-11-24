#!/usr/bin/env python3
"""Track J4f, y6_summary: assemble x[Y^6] from fw/y6_rule.json (rule groups + direct c_f / x^(2) terms) and the
direct three-loop group values from lenore (fw/direct_<graph>[_xi1].json, if present); compare with Paper II at
xi = 1; reversal symmetry; (H2) and soft-region summary; literal recipe."""
import sys, os, json, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from y6_terms import *

LOC = {'ep': ep, 'xi': xi, 'L': Lp, **{z.name: z for z in Z.values()}}
S = lambda e: sp.sympify(e, locals=LOC)
R = json.load(open(os.path.join(FW, 'y6_rule.json')))
A = [T.name for T in A_groups()]
rest = [T.name for T in B_terms() + M_terms() + F2T2_terms()]
miss = [n for n in A + rest if n not in R]
say('groups/terms present: %d of %d; missing: %s' % (len(A + rest) - len(miss), len(A + rest), miss[:8]))

def rev(name):
    g, s = name.split()
    pairs = [(int(g[1 + 2*i]), int(g[2 + 2*i])) for i in range(3)]
    rp = sorted(tuple(sorted((5 - a, 5 - b))) for a, b in pairs)
    return 'g' + ''.join('%d%d' % ab for ab in rp) + ' s%d' % (4 - int(s[1:]))

totA = 0; totAl = 0; totAy = 0; h2 = True; nsoft = 0; revok = True
for n in A:
    if n not in R: continue
    r = R[n]
    totA += S(r['x']); totAy += S(r['y']); totAl += S(r['xlit'])
    h2 &= S(r['H2']) == 0
    nsoft += len(r['softs'])
    m = rev(n)
    if m in R and sp.simplify(S(R[m]['x']) - S(r['x'])) != 0: revok = False
totR = 0; totRy = 0
for n in rest:
    if n in R:
        totR += S(R[n]['x']); totRy += S(R[n]['y'])
say('A groups: (H2) pole-free at large s for every group:', h2, '; soft regions used:', nsoft,
    '; reversal symmetry x(G, s) = x(G^R, 4-s):', revok)
say('sum of A groups (rule)     x =', nice(totA), ' ; y =', nice(totAy))
say('B + B\' + M1 + F2 + T2 (direct) x =', nice(totR), ' ; y =', nice(totRy))
tot = ser(sp.expand(totA + totR), 0); toty = ser(sp.expand(totAy + totRy), 0)
say('TOTAL x[Y^6] (rule) =', nice(tot))
say('TOTAL y =', nice(toty), '; L-dependence:', tot.has(Lp))
t1 = ser(sp.expand(tot.subs(xi, 1)), 0)
say('xi = 1: rule x =', nice(t1))
say('        Paper II =', nice(PAPER2_XI1))
say('        difference =', sp.simplify(t1 - PAPER2_XI1))
tl = ser(sp.expand((totAl + totR).subs(xi, 1)), 0)
say('literal recipe (all weights 1) at xi = 1: x =', nice(tl), '; - Paper II =', nice(sp.expand(tl - PAPER2_XI1)))
# direct three-loop group values (lenore)
for tag in ('', '_xi1'):
    files = sorted(glob.glob(os.path.join(FW, 'direct_g*%s.json' % tag)))
    files = [f for f in files if (tag == '_xi1') == f.endswith('_xi1.json')]
    if not files: continue
    D = {}
    for f in files: D.update(json.load(open(f)))
    nok = 0; nbad = 0; dtot = 0; dtoty = 0
    for n, v in sorted(D.items()):
        xr = S(R[n]['x']); yr = S(R[n]['y'])
        xd = S(v['x']); yd = S(v['y'])
        if tag == '_xi1': xr = xr.subs(xi, 1); yr = yr.subs(xi, 1)
        dx = sp.simplify(ser(sp.expand(xd - xr), 0)); dy = sp.simplify(ser(sp.expand(yd - yr), 0))
        if dx == 0 and dy == 0: nok += 1
        else:
            nbad += 1; say('  direct - rule  %-14s x: %s ; y: %s' % (n, nice(dx), nice(dy)))
        dtot += xd; dtoty += yd
    say('direct%s: %d groups, direct = rule for %d, differ for %d' % (tag, len(D), nok, nbad))
    say('   groups:', ' '.join(n.replace(' ', ':') for n in sorted(D)))
    if len(D) == len(A):
        dt = ser(sp.expand(dtot + (totR.subs(xi, 1) if tag else totR)), 0)
        say('direct%s TOTAL x =' % tag, nice(dt), '; - Paper II (xi=1) =', sp.simplify(sp.expand(dt.subs(xi, 1)) - PAPER2_XI1))
# soft regions by the loop number of the hard factor, against the counterterm terms without a site
soft = {0: 0, 1: 0}
for n in A:
    for j, c in R[n]['cjsx'].items():
        soft[int(j)] += lemma({int(j): S(c)})
M1 = sum(S(R[n]['x']) for n in rest if n.startswith('M1'))
T2v = S(R['T2']['x'])
say('soft regions with a one-loop hard factor (j = 0): x =', nice(ser(soft[0], 0)))
say('M1 (c_f^(1) missing vertex, two-loop graphs + one-loop with c_f^(1)): x =', nice(ser(M1, 0)))
say('   sum:', nice(ser(sp.expand(soft[0] + M1), 0)))
say('soft regions with a two-loop hard factor (j = 1): x =', nice(ser(soft[1], 0)))
say('T2 (x^(2) missing vertex in the one-loop graph): x =', nice(ser(T2v, 0)))
say('   sum:', nice(ser(sp.expand(soft[1] + T2v), 0)))
