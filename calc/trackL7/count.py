"""diagram census (no FORM): graph classes, weights and routings for both colour classes"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run, gen
for cls in ('P', 'S'):
    for func, kin in (('S', 1), ('V', 1), ('V', 2), ('R', 1), ('R', 2), ('G', 1)):
        for loops, nct in ((1, 0), (2, 0), (1, 1)):
            gs, em = run.graphs(func, kin, loops, nct, cls)
            print('==== cls %s %s kin %d: loops %d, counterterms %d: %d graphs' % (cls, func, kin, loops, nct, len(gs)))
            for g in gs:
                print('   ', gen.describe(g, gen.route(g, em)))
