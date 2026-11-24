"""
One-loop chiral triangle at (k,-k,0) in BMHV with d-dimensional k (khat^2 = u k^2),
exact in e.  i Gamma^{m1 m2 m3}(k,-k,0) = -a e Tr Y^3 K(e,u) (-k^2)^{-e} epsbar^{m1 m2 m3 s} kbar_s.
Also the insertions needed for the counterterm graphs:
  J(e,u) = sum over the three lines of the triangle with an extra factor qhat^2/D_q on that
  line  (a kinetic insertion c psibar i dslashbar P_R psi on a line equals -c(1+qhat^2/D_q)
  times the line; a vertex insertion equals c times the vertex).
Validation targets (Track M, khat = 0): K = 4/3 + e 26/9 + ..., J = (4/3) e + O(e^2).
"""
import sympy as sp
from bm import (GAM, PR, slash, levi_low, R1, L2, LK, U2, UK, FLD, EPS, U, loop1,
                vadd, vscale, series_of, check_trace_convention)

A, B, kap = sp.symbols('A B kap')
kbar = [kap, 0, 0, 0]
lbar = [A, B, 0, 0]

# ring expressions (k^2=-1, khat^2=-u)
KH = -U
K2 = FLD(-1)
x = -LK
lhat2 = x**2*KH + 2*x*UK + U2
lhatkhat = x*KH + UK
L2b = L2 - lhat2
LKb = LK - lhatkhat
KBAR2 = K2 - KH                     # kbar^2 = kap^2


def qbar(s):
    return [lbar[m] + s*kbar[m] for m in range(4)]


def qhat2(s):
    return lhat2 + 2*s*lhatkhat + s*s*KH


ORDERINGS = [  # legs in loop order: (leg index, momentum coefficient)
    [(0, 1), (1, -1), (2, 0)],
    [(0, 1), (2, 0), (1, -1)],
]


def proj_trace(order):
    """returns (sympy poly in A,B,kap, list of line s-values q_0,q_1,q_2)."""
    s = [0]
    for leg, pm in order[:-1]:
        s.append(s[-1] + pm)
    tot = 0
    import itertools
    for a in itertools.permutations([1, 2, 3]):
        idx = [None]*3
        for pos, (leg, pm) in enumerate(order):
            pass
        # a[leg] is the Lorentz index of leg
        Vs = [GAM[a[leg]]*PR for (leg, pm) in order]
        M = Vs[2]*slash(qbar(s[2]))*Vs[1]*slash(qbar(s[1]))*Vs[0]*slash(qbar(s[0]))
        tr = M.trace()
        tot += levi_low(a[0], a[1], a[2], 0)*kap*tr
    return sp.expand(tot), s


def to_ring(P):
    """sympy poly in A,B,kap (real coefficients) -> R1 element (coeffs in FLD)."""
    P = sp.Poly(sp.expand(P), A, B, kap)
    out = R1.zero
    for (i, j, m), c in P.terms():
        assert j % 2 == 0, ("odd B", i, j, m)
        c = FLD.from_expr(sp.nsimplify(c))
        # B^j = (A^2 - L2b)^(j/2); A^n kap^m = LKb^n kap^(m-n)
        jj = j//2
        for t in range(jj + 1):
            from math import comb
            n = i + 2*t
            coef = c*comb(jj, t)*(-1)**(jj - t)
            mm = m - n
            assert mm % 2 == 0, ("odd kap", i, j, m)
            out += coef*LKb**n*L2b**(jj - t)*(KBAR2**(mm//2) if mm >= 0 else 1/KBAR2**(-mm//2))
    return out


def lines_denoms(s):
    pl = sum(1 for x in s if x == 0)
    plk = sum(1 for x in s if x == 1)
    assert pl + plk == 3
    return pl, plk


def compute(eps_power_extra=0):
    """returns dict with value dicts for K and J (as functions of u, exact in e)."""
    Kval, Jval = {}, {}
    for order in ORDERINGS:
        P, s = proj_trace(order)
        N = to_ring(sp.expand(sp.I*P))          # i * Proj
        pl, plk = lines_denoms(s)
        # K: i*Proj/(-6 kbar^2)
        norm = 1/(-6*KBAR2)
        Kval = vadd(Kval, vscale(loop1(N, (pl, 0), (plk, 0), KH), norm))
        for line in range(3):
            sl = s[line]
            Nq = N*qhat2(sl)
            if sl == 0:
                v = loop1(Nq, (pl + 1, 0), (plk, 0), KH)
            else:
                v = loop1(Nq, (pl, 0), (plk + 1, 0), KH)
            Jval = vadd(Jval, vscale(v, norm))
    return Kval, Jval


if __name__ == "__main__":
    import time
    t0 = time.time()
    check_trace_convention()
    Kval, Jval = compute()
    import sympy as sp
    es, us = sp.symbols('e u')
    Ks = series_of(Kval, 1)
    Js = series_of(Jval, 1)
    print("K(e,u) =", sp.collect(sp.expand(Ks), es))
    print("J(e,u) =", sp.collect(sp.expand(Js), es))
    print("K at u=0:", sp.expand(Ks.subs(us, 0)), "  J at u=0:", sp.expand(Js.subs(us, 0)))
    print("time", time.time() - t0)
