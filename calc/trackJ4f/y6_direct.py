#!/usr/bin/env python3
"""Track J4f, y6_direct: direct d-dimensional evaluation at four-dimensional p != 0 of the Y^6 groups
(graph, site): the three-loop graph with the site plus every forest counterterm graph of R_j (Forcer three-loop
propagators with the rank-3 bar-moment table).  Run on lenore, one job per graph:
    python3 -I y6_direct.py <graph name> [sites]     ->  fw/direct_<graph>.json
"""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from y6_terms import *
T0 = time.time()

if __name__ == '__main__':
    g = sys.argv[1]
    sites = [int(a) for a in sys.argv[2:]] or list(range(5))
    fn = os.path.join(FW, 'direct_%s%s.json' % (g, '_xi1' if XI1 else ''))
    res = json.load(open(fn)) if os.path.exists(fn) else {}
    for T in A_groups():
        if not T.name.startswith(g + ' '): continue
        if T.site not in sites or T.name in res: continue
        t = time.time()
        xd, yd = group_direct(T)
        xd, yd = subs_xi(xd), subs_xi(yd)
        if XI1:                                   # Feynman-gauge run: every FORM part has gx = 0
            xd, yd = sp.expand(xd.subs(xi, 1)), sp.expand(yd.subs(xi, 1))
        res[T.name] = dict(x=str(xd), y=str(yd), sec=time.time() - t, xi1=XI1)
        json.dump(res, open(fn, 'w'), indent=0)
        say('%-16s direct x = %s ; y = %s  [%.0fs]' % (T.name, nice(xd), nice(yd), time.time() - t))
    say('done (%.0fs)' % (time.time() - T0))
