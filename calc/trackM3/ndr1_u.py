"""
Check of the u-independence of reading-point blobs (item 2) at one loop, with a d-dimensional
external momentum (khat^2 = u k^2), exact in e.

Scheme: d-dimensional gamma algebra, all P_R anticommuted to one slot, where gamma5 is the
four-dimensional one.  Representation of the d-dimensional Clifford algebra used here:
  gammabar^mu = g^mu (x) 1,   gammahat^a = g5 (x) Gamma^a_hat,   reading gamma5 = g5 (x) 1,
so a trace factorises into an explicit 4x4 trace times a hat-space trace
  tr_h[v1 ... vn] = sum over pairings (sign) prod vhat_i.vhat_j   (tr_h 1 = 1).
Odd part with gamma5 at slot s (after s elements of V1 S1 V2 S2 V3 S3): (1/2)(-1)^(s-1) tr[...].
Expected: K'(e,u) = K'(e) independent of u, and K'(e)/K'(0) = 1 + 2e (Track M: 4 + 8e at u = 0).
"""
import os
import sys
import itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa
import sympy as sp
from bm import GAM, PR, G5, slash, levi_low, FLD, loop1, series_of
import triangle as T

ORDERINGS = T.ORDERINGS


def hat_trace(vs):
    """vs: list of line labels s (hat vector qhat_s = lhat + s khat); returns ring element."""
    n = len(vs)
    if n == 0:
        return T.R1.one
    if n % 2:
        return T.R1.zero
    tot = T.R1.zero
    first = vs[0]
    for j in range(1, n):
        sgn = (-1)**(j - 1)
        rest = vs[1:j] + vs[j + 1:]
        a, b = first, vs[j]
        dot = T.lhat2 + (a + b)*T.lhatkhat + a*b*T.KH
        tot += sgn*dot*hat_trace(rest)
    return tot


def numerator(order, slots):
    """sum over projection index assignments; slots = [(weight, s)] gamma5 slot positions.
    Returns R1 element (bar parts -> via T.to_ring)."""
    s = [0]
    for leg, pm in order[:-1]:
        s.append(s[-1] + pm)
    tot = T.R1.zero
    for a in itertools.permutations([1, 2, 3]):
        lc = levi_low(a[0], a[1], a[2], 0)*T.kap
        V = [GAM[a[leg]] for (leg, pm) in order]
        for hset in itertools.product([0, 1], repeat=3):
            if sum(hset) % 2:
                continue
            # elements in trace order as in triangle.py: V2 S2 V1 S1 V0 S0  (S_j for line j)
            els = []
            for j in (2, 1, 0):
                els.append(V[j])
                els.append(G5 if hset[j] else slash(T.qbar(s[j])))
            hv = [s[j] for j in range(3) if hset[j]]
            ht = hat_trace(hv)
            for (w, sl) in slots:
                rot = els[sl:] + els[:sl]
                M = G5
                for x in rot:
                    M = M*x
                tr = sp.expand(sp.Rational(1, 2)*(-1)**(sl - 1)*w*lc*M.trace())
                if tr != 0:
                    tot += T.to_ring(sp.expand(sp.I*tr))*ht
    return tot, s


def K1(slotfun):
    val = {}
    for order in ORDERINGS:
        legs = [leg for (leg, pm) in order]
        N, s = numerator(order, slotfun(legs))
        pl, plk = T.lines_denoms(s)
        norm = 1/(-6*T.KBAR2)
        val = T.vadd(val, T.vscale(loop1(N, (pl, 0), (plk, 0), T.KH), norm))
    return val


def sym_at(leg):
    def f(legs):
        p = 2 - legs.index(leg)        # element index of the vertex is 2p; after = 2p+1, before = 2p
        return [(sp.Rational(1, 2), 2*p + 1), (sp.Rational(1, 2), 2*p if p > 0 else 6)]
    return f


if __name__ == "__main__":
    es, us = sp.symbols('e u')
    for leg in (2, 0):
        v = K1(sym_at(leg))
        ser = sp.expand(series_of(v, 2))
        print("reading point at leg %d (symmetric):  K'(e,u) =" % (leg + 1), sp.collect(ser, es))
    # BMHV for comparison (triangle.py, same normalisation): K = 4/3 - 2u/3 + e(26/9 - 10u/9)
