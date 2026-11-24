"""
Track M3: two-loop massless propagator integrals of the kite family with a NON-INTEGER
index on the rung (line 5), as needed for a one-loop bubble inserted on the internal photon
of the two-loop three-photon blob (Tr Y^5 Tr Y^2 at three loops).

Family (engine.F2 conventions, Euclidean D's, k^2 = 1):
  D1=l1^2, D2=l2^2, D3=(l1-k)^2, D4=(l2-k)^2, D5=(l1-l2)^2,
  F(a1,a2,a3,a4; n5 + c5 e) = int [dl1][dl2] prod D_i^-a_i.

Reduction (all identities are exact IBP relations, valid for any a5):
  * some a_i <= 0 (i=1..4): nested one-loop integrals (the engine's a1<=0 branch with the
    e-dependence of line 5 carried along).
  * a_i >= 2: lowering identity from d/dl1.(l1-k) (raises a5, lowers a1+a2+a3+a4):
      (a1-1) F(a1) = -(d-(a1-1)-2a3-a5) F(a1-1) + (a1-1) F(a1,a3-1)
                     + a5 F(a1-1,a3-1,a5+1) - a5 F(a1-1,a4-1,a5+1),
    mapped to the other lines by the symmetries (1<->2,3<->4) and (1<->3,2<->4).
  * a1..a4 = 1: tower in a5 from the triangle rule (lines 1,3,5) plus lowering:
      (d-2-2a) F(a) = -2(d-2-a) F(a-1) + R(a),  R = integrals with a vanishing line.
    For c5 != 0 the single master M = F(1,1,1,1; 1+e) is kept as a symbol (key MKEY).
For c5 = 0 everything must reproduce engine.F2 (tested in kite_test.py).
"""
import os
import sys
from functools import lru_cache
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "trackM2"))
from engine import (FLD, e, G, F2, vadd, vscale, vmul, _polyB, _rhopow, ZERO, ONE)

MKEY = ((1000, 1),)          # marker: the master F(1,1,1,1; 1+e), value supplied numerically
DD = 4 - 2*e


def _sym(a, perm):
    return tuple(a[p] for p in perm)


S12 = (1, 0, 3, 2)           # l1 <-> l2
S13 = (2, 3, 0, 1)           # l -> k - l
S14 = (3, 2, 1, 0)


@lru_cache(maxsize=None)
def F2x(a1, a2, a3, a4, n5, c5, test=False):
    if c5 == 0 and not test:
        return F2(a1, a2, a3, a4, n5)
    a = (a1, a2, a3, a4)
    if min(a) <= 0:
        if a1 <= 0:
            return _zero_line1(a1, a2, a3, a4, n5, c5)
        if a2 <= 0:
            return F2x(*_sym(a, S12), n5, c5, test)
        if a3 <= 0:
            return F2x(*_sym(a, S13), n5, c5, test)
        return F2x(*_sym(a, S14), n5, c5, test)
    if max(a) >= 2:
        if a1 >= 2:
            return _lower1(a1, a2, a3, a4, n5, c5, test)
        if a2 >= 2:
            return F2x(*_sym(a, S12), n5, c5, test)
        if a3 >= 2:
            return F2x(*_sym(a, S13), n5, c5, test)
        return F2x(*_sym(a, S14), n5, c5, test)
    # all ones
    if n5 == 1:
        return F2(1, 1, 1, 1, 1) if c5 == 0 else {MKEY: ONE}
    return _tower(n5, c5, test)


def _lower1(a1, a2, a3, a4, n5, c5, test=False):
    A5 = n5 + c5*e
    out = {}
    out = vadd(out, F2x(a1 - 1, a2, a3, a4, n5, c5, test), -(DD - (a1 - 1) - 2*a3 - A5))
    out = vadd(out, F2x(a1, a2, a3 - 1, a4, n5, c5, test), FLD(a1 - 1))
    out = vadd(out, F2x(a1 - 1, a2, a3 - 1, a4, n5 + 1, c5, test), A5)
    out = vadd(out, F2x(a1 - 1, a2, a3, a4 - 1, n5 + 1, c5, test), -A5)
    return vscale(out, FLD(1)/(a1 - 1))


def _Rterm(n5, c5, test=False):
    """R(a) for a = n5 + c5 e (all integrals with a vanishing line)."""
    A = n5 + c5*e
    t = [((2, 1, 0, 1, n5 - 1), ONE), ((1, 1, 0, 1, n5), A - 1), ((1, 1, 1, 0, n5), -(A - 1)),
         ((0, 1, 2, 1, n5 - 1), ONE), ((0, 1, 1, 1, n5), A - 1), ((1, 0, 1, 1, n5), -(A - 1)),
         ((2, 0, 1, 1, n5), -ONE), ((1, 1, 2, 0, n5), -ONE)]
    out = {}
    for idx, c in t:
        out = vadd(out, F2x(*idx, c5, test), c)
    return out


def _tower(n5, c5, test=False):
    if n5 > 1:
        A = n5 + c5*e
        v = vadd(vscale(F2x(1, 1, 1, 1, n5 - 1, c5, test), -2*(DD - 2 - A)), _Rterm(n5, c5, test))
        return vscale(v, 1/(DD - 2 - 2*A))
    # n5 < 1: use the relation at a = n5 + 1
    A = n5 + 1 + c5*e
    v = vadd(_Rterm(n5 + 1, c5, test), vscale(F2x(1, 1, 1, 1, n5 + 1, c5, test), -(DD - 2 - 2*A)))
    return vscale(v, 1/(2*(DD - 2 - A)))


def _zero_line1(a1, a2, a3, a4, n5, c5):
    """a1 <= 0: l1 loop over lines 3 (l1-k) and 5 (l1-l2), numerator D1^(-a1);
    engine.F2's a1<=0 branch with line 5 of index n5 + c5 e."""
    out = {}
    for (i3, i5, ir, iR, iRi), c in _polyB(-a1).terms():
        b3, b5 = a3 - i3, n5 - i5
        g1 = G(b3, 0, b5, c5)
        if not g1:
            continue
        # l1 integral: R^(d/2 - b3 - b5 - c5 e) * R^(iR - iRi), R = D4
        a4n = a4 - (2 - b3 - b5) - (iR - iRi)
        for (j2, j4), c2 in _rhopow(ir).terms():
            g2 = G(a2 - j2, 0, a4n - j4, 1 + c5)
            if not g2:
                continue
            out = vadd(out, vscale(vmul(g1, g2), c*c2))
    return out


