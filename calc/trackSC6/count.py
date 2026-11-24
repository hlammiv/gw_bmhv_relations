"""SC6 graph census (cycle-with-beads construction of gen.py): number of graphs and sum of weights per class,
scaleless graphs listed separately.  Reference numbers (calc/trackL8/count.out, Wick-contraction generator):
GG: one-loop fermion 1, two-loop 7, counterterm 8; GGG: one-loop fermion 2, two-loop 36, counterterm 30;
pure YM one loop GG 2, GGG 6 (these include scaleless graphs)."""
import os, sys
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen

REF = {('GG', 'F1'): 1, ('GG', 'S2'): 7, ('GG', 'CT1'): 8, ('GG', 'YM1'): 2,
       ('GGG', 'F1'): 2, ('GGG', 'S2'): 36, ('GGG', 'CT1'): 30, ('GGG', 'YM1'): 6}
ok = True
for func, exts in (('GG', ['E1', 'E2']), ('GGG', ['E1', 'E2', 'E3'])):
    for cls in ('YM1', 'F1', 'CT1', 'S2'):
        gl = gen.generate(exts, cls)
        cnt, ws = Counter(), Counter()
        nsl = 0
        for G, w in gl:
            L, mom, fams = gen.route(G)
            sl = gen.scaleless(G, mom, fams)
            nsl += sl
            c = ','.join('%s%s' % (t, '' if n == 1 else 'x%d' % n) for t, n in
                         sorted(Counter(t for t in G.nodes if not t.startswith('E')).items()))
            cnt[(c, sl)] += 1
            ws[(c, sl)] += w
        same = len(gl) == REF[(func, cls)]
        ok &= same
        print('%-4s %-4s: %3d graphs (%d scaleless)   reference %3d  [%s]' % (func, cls, len(gl), nsl, REF[(func, cls)],
                                                                         'PASS' if same else 'FAIL'))
        for (c, sl) in sorted(cnt):
            print('       {%s}%s  %d graphs, total weight %s' % (c, ' scaleless' if sl else '', cnt[(c, sl)], ws[(c, sl)]))
print('census', 'PASS' if ok else 'FAIL')
