"""trackL5: Feynman-rule building blocks, copied from calc/refL3/rules.py (referee code of Track L3).

Engine: copy of calc/refL2b's integral/algebra engine (eng/; validated there against Chetyrkin-Retey and
Larin-Vermaseren).  Nothing from calc/trackL2 or calc/trackL3 is imported.  All diagrams below were built here.

Conventions (Peskin, Minkowski): fermion propagator i qslash/q^2, fermion vertex i g T gamma^mu P_R (BMHV: gammabar),
gluon -i[g-(1-xi)qq/q^2]/q^2, three-gluon g f[...] (incoming momenta), ghost propagator i/q^2, ghost vertex
-g f^{abc} p_out^mu (a = outgoing ghost, b gluon, c incoming ghost).  Couplings and colour stripped; each loop gives
i a (wick).  Colour factors (computed by explicit epsilon contraction in SU(2) and rescaled to C_A) are applied in the
scripts.  Units: S_2 = index of the (right-handed, Weyl) representation.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "eng"))
from fractions import Fraction as Fr
from algebra import (T, prod, scal, trace, gluon_prop, three_gluon, gg_ct, new_idx, dvec, vadd, vsub, vneg,
                     K, Lv, P, pconst, pmul, padd)

def fp(q, n=1):
    return [T(pconst(1), n, [], [], dvec(q, n))]

def ghp(q):
    return [T(pconst(1), 1, [], [], dvec(q, 1))]

def ghv(pout, mu):
    """-g f p_out^mu, colour and g stripped"""
    return [T(pconst(-1), 0, [("v", pout, mu, False)])]

def vtx(n=1):
    return [T(pconst(1), n)]

def wick(n):
    return [T(pconst(1), n)]

def poly_xi(c0, c1):
    """c0 + c1*xi, xi = 1 - eta"""
    return padd(pconst(Fr(c0) + Fr(c1)), {(0, 1): -Fr(c1)} if c1 != 0 else {})

FLOOP = scal(Fr(-1, 2))      # closed fermion loop: -1, and 1/2 from P_R (gamma5-odd part dropped)


def bubble(a, b, q, bm, which=None):
    """i Pi^{ab}(q) from the fermion loop, colour S_2 delta, one loop in Lv.  q must be K or K-P."""
    if q == K:
        f1, f2 = Lv, vsub(Lv, K)
    elif q == vsub(K, P):
        f1, f2 = vsub(Lv, P), vsub(Lv, K)
    else:
        raise ValueError(q)
    el = [("i", a), ("s", f1), ("i", b), ("s", f2)]
    return prod(trace(el, bm), fp(f1), fp(f2), vtx(2), FLOOP, wick(1))


def dressed(mu, nu, q, bm, mode):
    """gluon line mu..nu with momentum q, dressed.  mode: 'bub' (fermion bubble, adds one loop),
    or ('ct', kind, coefpoly) two-point counterterm insertion.  Returns list of T."""
    a, b = new_idx("x"), new_idx("y")
    if mode == "bub":
        ins = bubble(a, b, q, bm)
    else:
        _, kind, coef = mode
        ins = gg_ct(a, b, q, kind, coef)
    return prod(gluon_prop(mu, a, q), ins, gluon_prop(b, nu, q))


# GG counterterm sets in units a S_2 (coefficients of 1/eps handled by caller via 'sing' flag)
def gg_cts(bm):
    """list of (kind, coef, is_singular)"""
    if bm:
        return [("Tbar", pconst(Fr(-2, 3)), True), ("evan", pconst(Fr(-1, 3)), True),
                ("Tbar", pconst(Fr(5, 6)), False), ("GddG", pconst(Fr(1, 6)), False)]
    return [("T", pconst(Fr(-2, 3)), True)]


def ggg_cts(bm):
    if bm:
        return [(pconst(Fr(-2, 3)), True), (pconst(Fr(1, 6)), False)]
    return [(pconst(Fr(-2, 3)), True)]


def triangle(mu, kmu, nu, knu, rho, krho, bm, mom):
    """f-part of the fermion triangle, to replace g f^{bdh} V^{mu nu rho}(k_mu,k_nu,k_rho) (incoming momenta):
    returns (i/2) S_2 (t1 - t2) with t = (-1/2) tr[...] i^3 i^3 wick ; colour f^{bdh} left out.
    mom: function giving the three propagator momenta for orientation 1 in terms of Lv (must be in family).
    Orientation 1: tr[g_mu S(q1) g_nu S(q2) g_rho S(q3)], q2 + k_nu = q1, q1 + k_mu = q3, q3 + k_rho = q2.
    Orientation 2: tr[g_mu S(r1) g_rho S(r2) g_nu S(r3)], r2 + k_rho = r1, r1 + k_mu = r3, r3 + k_nu = r2."""
    (q1, q2, q3), (r1, r2, r3) = mom
    assert vadd(q2, knu) == q1 and vadd(q1, kmu) == q3 and vadd(q3, krho) == q2
    assert vadd(r2, krho) == r1 and vadd(r1, kmu) == r3 and vadd(r3, knu) == r2
    t1 = prod(trace([("i", mu), ("s", q1), ("i", nu), ("s", q2), ("i", rho), ("s", q3)], bm),
              fp(q1), fp(q2), fp(q3), vtx(3), FLOOP, wick(1))
    t2 = prod(trace([("i", mu), ("s", r1), ("i", rho), ("s", r2), ("i", nu), ("s", r3)], bm),
              fp(r1), fp(r2), fp(r3), vtx(3), FLOOP, wick(1))
    # (i/2)(t1 - t2)
    return prod(t1, [T(pconst(Fr(1, 2)), 1)]) + prod(t2, [T(pconst(Fr(-1, 2)), 1)])
