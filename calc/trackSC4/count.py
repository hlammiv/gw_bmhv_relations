"""SC4: graph counts per function / order / colour class (own generator), with symmetry factors"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import feyn
from run import externals
for func, kin in (('S', 1), ('V', 1), ('V', 2), ('R', 1), ('R', 2), ('G', 1)):
    ext, em = externals(func, kin)
    for cls in 'PS':
        row = []
        for L, nct in ((1, 0), (2, 0), (1, 1)):
            gs = feyn.field_graphs(ext, L, nct, cls)
            nz = 0
            for g in gs:
                B = feyn.build(g, em, L, True, func)
                if B is not None:
                    nz += 1
            row.append('%d(%d)' % (len(gs), nz))
        print('%s%d %s: one-loop %s, two-loop %s, one-loop x ct %s   [total (non-scaleless)]' % (func, kin, cls, *row), flush=True)
