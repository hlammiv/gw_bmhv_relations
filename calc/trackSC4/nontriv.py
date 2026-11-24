"""SC4: number of individual two-loop-order graphs with an O(eta) pole (the cancellation is not graph by graph)"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import pole
for t, keys in (('V1BP', ('A1', 'B1', 'C0')), ('V2BP', ('A1', 'B1', 'C0')), ('V1BS', ('A1', 'B1', 'C0')),
                ('V2BS', ('A1', 'B1', 'C0')), ('R1BP', ('f1',)), ('R2BP', ('f1',))):
    d = pickle.load(open('res_%s.pkl' % t, 'rb'))['diag']
    two = [x for x in d if x[1] == 2]
    nz = sum(1 for lab, o, v in two if any(pole(v.get(k, 0)) != 0 for k in keys))
    print('%s: %d of %d two-loop-order graphs have an O(eta) pole' % (t, nz, len(two)))

# R2BP: the generator gives 10 two-loop + 6 one-loop x ct graphs (count.out); one graph, the crossed ladder
# (ghost line and fermion line joined by two crossed gluons), has zero colour in C2^2, C2CA, CA^2 and is skipped
# by run.py, so res_R2BP.pkl holds 9 + 6 = 15.  Print the colour of every two-loop R2 pure-gauge graph.
import feyn, run
gs, em = run.graphs('R', 2, 2, 0, 'P')
print('R2BP two-loop graphs, colour (C2^2, C2CA, CA^2):')
for g in gs:
    B = feyn.build(g, em, 2, True, 'R')
    if B is None:
        print('  scaleless', run.label(g))
        continue
    B.func = 'R'
    print('  %-70s %s' % (run.label(g), [c for _, c in feyn.fit_colour(B)]))
