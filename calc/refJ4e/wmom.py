"""Referee J4e: moments of rank-r projected Gram entries of two vectors under the orthogonal group O(N),
derived from Wishart generating functions (independent of any worker table).

Problem: u, w in R^N (here the (d-1)-dim space orthogonal to the 4-dim external momentum), P a projector of rank r
(here the 3-dim bar-transverse space), rotation-averaged.  Want
   E[ (Pu.Pu)^a (Pw.Pw)^b (Pu.Pw)^c ]  =  sum_mu C_mu (u.u)^al (w.w)^be (u.w)^ga .
Gaussian trick: let the N x 2 matrix Z have iid rows N(0, Sigma).  Its law is O(N)-invariant, so conditional on the
Gram U = Z^T Z the orientation is Haar.  Hence E_G[mono(Gram of PZ)] = sum_mu C_mu E_G[mu(U)], and Gram(PZ) ~ Wishart_r,
U ~ Wishart_N.  Wishart moments from E[exp tr(Theta S)] = det(1 - 2 Theta Sigma)^{-m/2}; matching coefficients of the
Sigma monomials gives a square linear system for C (rational in N, r).
"""
import sympy as sp
from functools import lru_cache
import itertools

m_ = sp.Symbol('m')
s11, s22, s12, t11, t22, t12 = sp.symbols('s11 s22 s12 t11 t22 t12')


rho = sp.Symbol('rho')


def monos(dk, dl):
    """Gram monomials (a,b,c) with 2a+c = dk, 2b+c = dl"""
    out = []
    for c in range(0, min(dk, dl) + 1):
        if (dk - c) % 2 == 0 and (dl - c) % 2 == 0:
            out.append(((dk - c) // 2, (dl - c) // 2, c))
    return out
from fractions import Fraction
from math import comb, factorial as fact
from sympy.polys.matrices import DomainMatrix


@lru_cache(None)
def poch_half(n):
    """(m/2)_n as a sympy Poly in m over QQ"""
    p = sp.Poly(1, m_, domain='QQ')
    for k in range(n):
        p = p * sp.Poly(m_ / 2 + k, m_, domain='QQ')
    return p


@lru_cache(None)
def wm_rho(a, b, c):
    """E[S11^a S22^b S12^c], S ~ Wishart_m(Sigma), Sigma = [[1,rho],[rho,1]] (bihomogeneity: no loss at fixed bidegree).
    MGF det(1 - 2 Theta Sigma)^{-m/2} = (1 - 2X + 4Y)^{-m/2} = sum_{i,j} (m/2)_{i+j}/(i! j!) (2X)^i (-4Y)^j,
    X = t11 + t22 + 2 rho t12, Y = (1 - rho^2)(t11 t22 - t12^2), tr(Theta S) = t11 S11 + t22 S22 + 2 t12 S12.
    Returns dict rho-power -> Poly in m."""
    out = {}
    for k in range(0, c // 2 + 1):
        for jk in range(0, min(a, b) + 1):
            j = jk + k
            i1, i2, i3 = a - jk, b - jk, c - 2*k
            i = i1 + i2 + i3
            base = Fraction(fact(i), fact(i1) * fact(i2) * fact(i3)) * 2**i3 * comb(j, k) * (-1)**k
            base *= Fraction(2**i * (-4)**j, fact(i) * fact(j))
            base *= Fraction(fact(a) * fact(b) * fact(c), 2**c)
            # rho^{i3} (1 - rho^2)^j
            for q in range(j + 1):
                cr = base * comb(j, q) * (-1)**q
                z = i3 + 2*q
                term = poch_half(i + j) * sp.Rational(cr.numerator, cr.denominator)
                out[z] = out[z] + term if z in out else term
    return out


def wm(a, b, c, mval):
    d = wm_rho(a, b, c)
    return sp.expand(sum(p.as_expr().subs(m_, mval) * rho**z for z, p in d.items()))


@lru_cache(None)
def table(dk, dl, N, r):
    """dict target (a,b,c) -> dict mu -> C  (rational functions of N; r numeric or symbol)"""
    ms = monos(dk, dl)
    K = sp.QQ.frac_field(N) if isinstance(N, sp.Symbol) else sp.QQ
    def col(mu, mval):
        d = wm_rho(*mu)
        return [K.convert(sp.Poly(d[z], m_).as_expr().subs(m_, mval)) if z in d else K.zero for (x, y, z) in ms]
    M = DomainMatrix([[c for c in row] for row in zip(*[col(mu, N) for mu in ms])], (len(ms), len(ms)), K)
    Minv = M.inv()
    out = {}
    for t in ms:
        rhs = DomainMatrix([[v] for v in col(t, r)], (len(ms), 1), K)
        sol = (Minv * rhs).to_Matrix()
        out[t] = {mu: sp.factor(sol[i]) for i, mu in enumerate(ms)}
    return out


def check():
    N = sp.Symbol('N')
    print('E[Pu.Pu] =', table(2, 0, N, 3)[(1, 0, 0)], ' expected 3/N')
    print('E[(Pu.Pu)^2] =', table(4, 0, N, 3)[(2, 0, 0)], ' expected 15/(N(N+2))')
    for t, v in table(2, 2, N, 3).items(): print('  ', t, v)
    # rank = N must give the identity (N = r = 3, 5)
    for rr in (3, 5):
        for (dk, dl) in [(2, 2), (4, 2), (3, 3), (4, 4), (6, 2), (5, 3), (6, 6), (8, 4)]:
            T = table(dk, dl, rr, rr)
            ok = all(sp.simplify(T[t].get(mu, 0) - (1 if mu == t else 0)) == 0 for t in T for mu in T)
            print('  r=N=%d identity for' % rr, (dk, dl), ok)
    # r = 0 must give zero
    T = table(4, 4, N, 0); print('  r=0 zero:', all(v == 0 for t in T for v in T[t].values()))
    # Monte Carlo at N = 7, r = 3, two configurations of degree 6 and 8
    import numpy as np
    rng = np.random.default_rng(2)
    Nn, rr = 7, 3
    U = rng.normal(size=Nn); W = rng.normal(size=Nn)
    for (dk, dl) in [(4, 2), (4, 4)]:
        T = table(dk, dl, N, 3)
        exact = {t: sum(float(v.subs(N, Nn)) * (U @ U)**mu[0] * (W @ W)**mu[1] * (U @ W)**mu[2] for mu, v in T[t].items()) for t in T}
        acc = {t: 0.0 for t in T}; S = 60000
        for _ in range(S):
            Q, _r = np.linalg.qr(rng.normal(size=(Nn, Nn)))
            pu = (Q.T @ U)[:rr]; pw = (Q.T @ W)[:rr]
            for t in T: acc[t] += (pu @ pu)**t[0] * (pw @ pw)**t[1] * (pu @ pw)**t[2]
        for t in T: print('  MC', (dk, dl), t, round(acc[t] / S, 3), 'exact', round(exact[t], 3))


if __name__ == '__main__':
    check()
