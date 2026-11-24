"""Track L8: diagram census (no FORM): graph classes, weights and routings for GG, GGG (cls Q, P) and the ghost."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run, gen
for func, cls, orders in (('GG', 'Q', ((1, 0), (2, 0), (1, 1))), ('GG', 'P', ((1, 0),)),
                          ('GGG', 'Q', ((1, 0), (2, 0), (1, 1))), ('GGG', 'P', ((1, 0),)),
                          ('G', 'S', ((1, 0), (2, 0), (1, 1)))):
    for loops, nct in orders:
        gs, em = run.graphs(func, loops, nct, cls)
        print('==== %s cls %s: loops %d, counterterms %d: %d graphs' % (func, cls, loops, nct, len(gs)))
        for g in gs:
            print('   ', gen.describe(g, gen.route(g, em)))
