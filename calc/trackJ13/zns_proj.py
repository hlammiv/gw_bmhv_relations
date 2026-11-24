"""Z5^ns from single scalar projections (Larin: 'multiply with gamma_mu gamma_5 and take the trace'),
each normalized by its own tree value; a = alpha/4pi, QED, general covariant gauge.
Larin's condition (hep-ph/9302240 Eq. recep) is for R-operated vertices:
    Z_2 [ Z5 Zms Gamma_A(a0, eta0) - Gamma_V(a0, eta0) ] -> 0   (eps -> 0),
with Z_2 = 1 - (1-eta) a/eps (QED one loop; Z_2^(2) multiplies the tree difference = 0),
a0 = Z_a a, a0 (1 - eta0) = a (1 - eta)   (xi' renormalizes with Z_3 = 1/Z_a).
(Revised after the referee report: the first version dropped Z_2 and the xi renormalization.)
usage: python3 -I zns_proj.py [J|SYM]     J = Larin eps g^3 form, SYM = 1/2(g^mu g5 - g5 g^mu)
"""
import json
import os
import sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import quark  # noqa: E402
from combine import trunc  # noqa: E402

ep, eta, a, nf = sp.symbols("ep eta a n_f")
Dd = sp.Symbol("D")


def load(cls, tag, k):
    s = 0
    for i, g in enumerate(quark.graphs(cls)):
        d = json.load(open(os.path.join(HERE, "results", "q%s_%s_%02d.json" % (cls, tag, i))))
        s += sp.sympify(d["res"][k], locals={"ep": ep, "eta": eta})
    return sp.expand(s)


def extract(get, treeA, treeV, label):
    """get(cls, op, k) -> bare projection; treeA/treeV[k] -> tree projection in D dims."""
    Za = 1 + sp.Rational(4, 3)*nf*a/ep
    eta0 = 1 - (1 - eta)/Za                     # a0 (1 - eta0) = a (1 - eta)
    Z2 = 1 - (1 - eta)*a/ep
    out = {}
    for k in ("P1", "P2"):
        def r(o, tree):
            inv = sp.series(1/tree[k], ep, 0, 5).removeO()
            one = get("NS1", o, k).subs(eta, eta0)
            num = Za*a*one + a**2*(get("NS2", o, k) + nf*get("NSf", o, k))
            num = sp.expand(sp.series(sp.expand(num), a, 0, 3).removeO())
            return sp.expand(1 + num*inv)
        A, V = r("A", treeA), r("V", treeV)
        z1, z2, zp = sp.symbols("z1 z2 zp")
        X = sp.expand(Z2*((1 + z1*a + z2*a**2)*(1 + zp*a**2/ep)*A - V))
        X1 = trunc(X.coeff(a, 1), 0)
        s1 = sp.solve(X1.coeff(ep, 0), z1)[0]
        X2 = trunc(X.coeff(a, 2).subs(z1, s1), 0)
        spp = sp.solve(X2.coeff(ep, -1), zp)[0]
        s2 = sp.solve(X2.coeff(ep, 0).subs(zp, spp), z2)[0]
        print("%s %s: a^1 pole %s; a^2 double pole %s" % (label, k, sp.simplify(X1.coeff(ep, -1)),
                                                          sp.simplify(X2.coeff(ep, -2))))
        print("%s %s: Z5^ns = 1 + (%s) a + (%s) a^2 ; Z_MS^ns pole = %s a^2/ep"
              % (label, k, s1, sp.collect(sp.simplify(s2), nf), sp.simplify(spp)))
        out[k] = (s1, sp.simplify(s2), sp.simplify(spp))
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "J"
    M = quark.gram()
    tV = {"P1": M["V"][0, 0].subs(Dd, 4 - 2*ep), "P2": M["V"][1, 0].subs(Dd, 4 - 2*ep)}
    if which == "J":
        tA = {"P1": M["A"][0, 0].subs(Dd, 4 - 2*ep), "P2": M["A"][1, 0].subs(Dd, 4 - 2*ep)}
        extract(lambda c, o, k: load(c, o, k), tA, tV, "Larin-form")
    print("Larin QED: Z5^ns = 1 - 4a + (22 + 4/9 n_f) a^2 ; Z_MS^ns = 1 - (8/3) n_f a^2/ep")
