"""diagram census (no FORM): prints the graph classes, weights and routings"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run, gen
for func, kin in (('S', 1), ('V', 1), ('V', 2), ('G', 1), ('R', 1), ('R', 2)):
    for loops, nct in ((1, 0), (2, 0), (1, 1)):
        gs, em = run.graphs(func, kin, loops, nct)
        print('==== %s kin %d: loops %d, counterterms %d: %d graphs' % (func, kin, loops, nct, len(gs)))
        for g in gs:
            print('   ', gen.describe(g, gen.route(g, em)))
