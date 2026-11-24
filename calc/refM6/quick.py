"""Short (<20 s, <200 MB) per-graph version of lp_regions.py: box and LP sample count from argv.
Usage: python3 -I quick.py "<graph name>" 0,-1,-2,-4 300  (names as in lp_regions.GRAPHS)"""
import sys, time
sys.path.insert(0, __import__('os').path.dirname(__file__))
import numpy as np
import lp_regions as m
from fractions import Fraction
name = sys.argv[1]
t0 = time.time()
e, d = m.GRAPHS[name]()
pts, L = m.lp_points(e)
X = list(pts); P = np.array(X, dtype=np.int64); W = np.array([pts[x] for x in X], dtype=np.int64)
A = m.scan(P, W, box=tuple(int(x) for x in sys.argv[2].split(",")))
B = m.envelope(P, W, int(sys.argv[3]), np.random.default_rng(7))
Bs = {tuple(int(v) for v in r) for r in B if all(v.denominator == 1 for v in r)}
nonint = [r for r in B if any(v.denominator != 1 for v in r)]
print("%-28s pts %d  scan %d  LP %d  same %s  non-integer LP normals %d  (%.0fs)" % (name, len(P), len(A), len(Bs), A == Bs, len(nonint), time.time() - t0))
for r in sorted(A | Bs, key=sum):
    w, g = m.power(r, P, W, e, d)
    soft = [e[i][0] + ("" if e[i][3] == "f" else "(ph)") for i, x in enumerate(r) if x]
    print("   omega=%g eps-part=%g  r in {0,-2}: %s  hits %d  soft: %s" % (w, g, set(r) <= {0, -2}, B.get(tuple(Fraction(x) for x in r), 0), " ".join(soft) or "(hard)"))
