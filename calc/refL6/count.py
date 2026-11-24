import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graphs as G
for nm, ext in (('V', ['Xpsi', 'Xpsibar', 'Xg']), ('S', ['Xpsi', 'Xpsibar']), ('G', ['Xc', 'Xcb'])):
    for lp, nct in ((1, 0), (2, 0), (1, 1)):
        gl = []
        for c in G.contents(ext, lp, nct):
            gl += G.enumerate_graphs(ext, c)
        print(nm, lp, nct, len(gl), sorted(str(g.weight) for g in gl), flush=True)
