import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import dressed
from engine import series_of
import sympy as sp
t0 = time.time()
r = dressed.compute(verbose=False, tree=True, nproc=8)
print("tree-photon weights through the dressed.py wrapper (u=0):")
print("  F :", sp.expand(series_of(r[("F","c")], 1)), "  [twoloop.out: 8/3 + e(31/2 - 12 zeta3)]")
print("  G :", sp.expand(series_of(r[("G1","c")], 1)), "  [twoloop.out: 2/3 + 143 e/36]")
print("time %.0fs" % (time.time() - t0))
