"""
Item 2: the three-loop Y^2 TrY^5 vertex x = x_pole/e + x_L L + x_const, y, for reading-point
prescriptions, from the reading-point blobs through O(e) (ndr_order_e.out, Track M generator).

Why only u = 0 is needed: with d-dimensional algebra and a single four-dimensional gamma5
(= -(i/4!) eps4 gamma gamma gamma gamma), every diagram of the blob is d-dimensionally covariant except
for the constant tensor eps4.  After the loop integrations the only tensor is eps4^{m1 m2 m3 s} k_s
(three free indices and one vector), so the blob is f(k^2) epsbar kbar with NO dependence on
u = khat^2/k^2:  D'(e,u) = D'(e).  The outer loop then needs only the n = 0 kernel I_0(j).
Open line: the blob's free indices are barred; the hat part of the open-line propagator is odd in
khat and integrates to zero, so the open line equals the BMHV one (outer.py) [A].

Blob in Track M2 units: R(k) = sum_j c_j(e) (-k^2)^(-j e)  ->  x = sum_j c_j(e) I_0(j).
"""
import os
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa
import sympy as sp
from outer import outer
from engine import FLD, series_of

es = sp.Symbol('e')
z3 = sp.zeta(3)


def kernel(j):
    x, y = outer({0: {(): FLD(1)}}, j)
    return sp.expand(series_of(x, 1)), sp.expand(series_of(y, 1))


I = {j: kernel(j) for j in (1, 2)}
for j in (1, 2):
    print("outer kernel I_0(%d): x = %s ;  y = %s" % (j, I[j][0], I[j][1]))

# blobs (M2 units = Track M units / i), from ndr_order_e.out:   value = d0 + d1 e   (no poles)
one = {"leg3": (4, 8), "bose": (sp.Rational(4, 3), sp.Rational(8, 3))}
two = {"leg3": (16, -4*(-25 + 12*z3)),                     # vertex slot (Larin's symmetric vertex), gauge part 0
       "leg1": (0, 0), "leg2": (0, 0),
       "out3": (4, -6*(-7 + 8*z3)), "out1": (-2, sp.Rational(-29, 3) + 8*z3),
       "out2": (-2, sp.Rational(-29, 3) + 8*z3)}
gauge = {"out3": (0, 4), "out1": (0, -2), "out2": (0, -2)}   # (1-xi) coefficients (others 0)
two["boseV"] = tuple(sp.Rational(1, 3)*sum(two[k][i] for k in ("leg3", "leg1", "leg2")) for i in range(2))  # noqa
two["boseO"] = tuple(sp.Rational(1, 3)*sum(two[k][i] for k in ("out3", "out1", "out2")) for i in range(2))  # noqa
xi = sp.Symbol('xi')


def blob_val(dd):
    return dd[0] + dd[1]*es + (dd[2] if len(dd) > 2 else 0)*es*(1 - xi)


def withg(name):
    """Feynman part plus (1-xi) x gauge part (O(e))."""
    g = gauge.get(name, (0, 0))
    return (two[name][0], two[name][1], g[1])


def vertex(pieces):
    """pieces: list of (coefficient d0 + d1 e, j).  Returns (x series, y series, L coefficient)."""
    xs = sum(sp.expand(blob_val(c)*I[j][0]) for c, j in pieces)
    ys = sum(sp.expand(blob_val(c)*I[j][1]) for c, j in pieces)
    xs = sp.expand(sp.series(xs, es, 0, 1).removeO())
    ys = sp.expand(sp.series(ys, es, 0, 1).removeO())
    # x(p) = sum_j (-p^2)^{-(j+1)e} X_j:  L-coefficient = -sum (j+1) Res X_j
    Lc = -sum((j + 1)*sp.expand(blob_val(c)*I[j][0]).coeff(es, -1) for c, j in pieces)
    return xs, ys, sp.simplify(Lc)


def show(name, pieces):
    xs, ys, Lc = vertex(pieces)
    pole = sp.simplify(xs.coeff(es, -1))
    const = sp.simplify(xs.coeff(es, 0))
    print("%-58s x = %s/e + (%s) L + [%s],  y = %s" %
          (name, pole, Lc, sp.collect(sp.expand(const), xi), sp.simplify(ys.coeff(es, 0))))
    return pole, Lc, const


print()
print("prescription (slot of gamma5 in the closed loop; zero-momentum leg = external photon)")
show("external vertex (symmetric), no Larin factor", [(two["leg3"], 2)])
show("external vertex + Larin factor 1-4aY^2 at the reading vertex", [(two["leg3"], 2), ((-4*one["leg3"][0], -4*one["leg3"][1]), 1)])
show("Bose average, vertex slot", [(two["boseV"], 2)])
show("Bose average, vertex slot + Larin factor at each reading leg", [(two["boseV"], 2), ((-4*one["bose"][0], -4*one["bose"][1]), 1)])
show("'outside', reading leg = external photon (with gauge part)", [(withg("out3"), 2)])
gauge["boseO"] = (0, sp.Rational(1, 3)*sum(gauge[k][1] for k in ("out3", "out1", "out2")))
show("'outside', Bose average (with gauge part)", [(withg("boseO"), 2)])
show("internal photon vertex (blob identically 0)", [((0, 0), 2)])
print("gauge parts included: vertex slot 0 through O(e); 'outside' leg 3: (1-xi)*4e (enters x_const"
      " through the pole of I_0(2)), legs 1,2: (1-xi)*(-2e); Bose average of 'outside': 0.")
print("Larin rows: constants hold for the open-line rule (hat part dropped, 4D identity, g5^4D P_R = P_R);"
      " an O(e) change c*e of the rule shifts them by 4c (4c/3); poles, L, y are rule-independent.")
