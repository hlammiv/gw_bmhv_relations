"""Track L8: cost estimate for the two-loop GGGG function (S2 colours, class Q) at (p,-p,0,0): graph census only."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen
gen.EXT['eg4'] = 'g'
ext = ['eg', 'eg2', 'eg3', 'eg4']
for loops, nct in ((1, 0), (2, 0), (1, 1)):
    t0 = time.time()
    n = 0
    nterm = 0
    for c in gen.contents(ext, loops, nct, 'Q'):
        gs = gen.enumerate_graphs(ext, c, loops, 'Q')
        n += len(gs)
        nterm += sum(3 if ('4' in c or '4s' in c) else (24 if '4t' in c else 1) for _ in gs)
        print('   content %s: %d graphs' % (c, len(gs)), flush=True)
    print('GGGG cls Q loops %d ct %d: %d graphs, %d colour-Lorentz terms (%.0fs)' % (loops, nct, n, nterm, time.time() - t0), flush=True)
