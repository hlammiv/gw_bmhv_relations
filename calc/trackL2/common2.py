"""Two-loop set-up for Track L2: algebra on top of engine.py (propagator integrals, p = (P,0,0,0), phat = 0).
Mirrors calc/trackL/l_engine.wl: pr4 / prD -> component polynomials; K, L loop momenta, P external."""
import sympy as sp
from engine import ctx, G, Res, wick1, wick2, sE, sL, sXi, z3
from algebra import Alg, idx, vec, vadd, vneg

k0, l0, a11, a12, a22, h11, h12, h22, P, xi, eps = (G[n] for n in
                                                    ['k0', 'l0', 'a11', 'a12', 'a22', 'h11', 'h12', 'h22', 'P', 'xi', 'eps'])
ONE = ctx.from_dict({}) + 1
BAR = {('K', 'K'): k0 * k0 + a11, ('K', 'L'): k0 * l0 + a12, ('L', 'L'): l0 * l0 + a22,
       ('K', 'P'): k0 * P, ('L', 'P'): l0 * P, ('P', 'P'): P * P}
HAT = {('K', 'K'): h11, ('K', 'L'): h12, ('L', 'L'): h22}


def sp2(t, a, b):
    key = tuple(sorted((a, b)))
    v = BAR[key]
    if t == 'D':
        v = v + HAT.get(key, ONE * 0)
    return v


A = Alg(ctx, sp2, 4 - 2 * eps)
Kv, Lv, Pv = vec(K=1), vec(L=1), vec(P=1)
KP = vec(K=1, P=1)
LP = vec(L=1, P=1)
KmL = vec(K=1, L=-1)
LmK = vec(K=-1, L=1)
DD = 4 - 2 * eps          # ring element
GX = ONE - xi             # (1 - xi)


def num(e):
    return A.scalar_value(A.contract(e))


def s1(r, order=0):
    return sp.expand(r.series(order))


def ser(x, order=0):
    if isinstance(x, Res):
        return sp.expand(x.series(order))
    return sp.expand(x)


def cl(x):
    x = sp.expand(x)
    return sp.collect(x, [sE, sL], sp.factor)


def TN(Gv, Qv, dG):
    """solve G = dG A + B P2, Q = A P2 + B P2^2 at P2 = 1 (P2 = p^2);  returns (T, N) with
       Pi = T (pp - p^2 g) + N pp  ->  A = -T p^2, B = T + N"""
    Bv = sp.Symbol('Bv')
    Av = sp.Symbol('Av')
    sol = sp.solve([sp.Eq(Gv, dG * Av + Bv), sp.Eq(Qv, Av + Bv)], [Av, Bv], dict=True)[0]
    Tv = -sol[Av]
    Nv = sol[Av] + sol[Bv]
    return Tv, Nv


def trunc(x, order=0):
    """Laurent truncation in eps at eps^order"""
    return sp.expand(sp.series(sp.expand(x), sE, 0, order + 1).removeO())


def TNs(Gv, Qv, dG):
    Tv, Nv = TN(Gv, Qv, dG)
    return trunc(Tv), trunc(Nv)
