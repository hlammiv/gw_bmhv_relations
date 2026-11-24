"""J13d diagnostics: bare three-loop lhs by vertex class (normalized to L1(0)), Furry-type sums,
gauge-parameter degree before and after summation."""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runs13d as R  # noqa: E402
from combine13d import trunc, clean, part, MONOS, cF, cA, ep, eta, nf  # noqa: E402

gs = R.graphs("L3")
l0 = R.total("L1")[0].coeff(ep, 0)
by = {}
maxdeg = 0
for i, g in enumerate(gs):
    r = R.result("L3", i, "PG")
    maxdeg = max(maxdeg, sp.degree(sp.expand(r), eta))
    k = R.specsum(g["spec"])
    by[k] = by.get(k, 0) + (nf if R.G.has_nf(g) else 1) * r
tot = 0
print("bare L3 / L1(0), by vertex class (J = quark vertices on the J5 loop, Y = on a second quark loop,"
      " G 3-gluon, H ghost, F 4-gluon); 1/ep^3, 1/ep^2, 1/ep poles and finite part at Feynman gauge")
for k, v in by.items():
    v = sp.expand(v / l0)
    tot += v
    t = trunc(v, 0)
    print("%-8s" % k, [clean(t.coeff(ep, j).subs(eta, 0)) for j in (-3, -2, -1, 0)])
print("largest power of xi in a single graph:", maxdeg, "; in the sum:", sp.degree(sp.expand(tot), eta))
f = sp.expand(by["J3Y3"])
print("J3Y3 (three gluons between the J5 loop and a second quark loop) sum:", sp.simplify(f))
for k, m in MONOS.items():
    print("bare L3 %-8s xi-degree %s" % (k, sp.degree(part(tot, m), eta) if part(tot, m) != 0 else None))
