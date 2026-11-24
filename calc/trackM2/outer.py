"""
Outer loop: open right-handed fermion line with two photons attached to a gamma5-odd
photon three-point blob at (k,-k,0), zero momentum at the external photon.
  i Gamma_blob^{rho nu mu}(k,-k,0) = -a^L e TrY^(2L+1) Kb(k) epsbar^{rho nu mu s} kbar_s,
  Kb(k) = sum_n K_n(e) (khat^2/k^2)^n (-k^2)^(-j e).
Then  i Gamma^mu_{psi psibar A}(p,p,0) = i a^(L+1) e Y^2 TrY^(2L+1) [x gbar^mu + y pbar^mu pbarslash/pbar^2] P_R
with  [x gbar^mu + y ...] P_R = i int[dk] Kb(k) N^mu /(D_{p-k} D_k^2),
      N^mu = gbar_nu (pbarslash - kbarslash) gbar_rho P_R epsbar^{rho nu mu s} kbar_s.
(The gauge part of the two photon propagators drops: k_rho epsbar^{rho nu mu s} k_s = 0.)
External p four-dimensional, -p^2 = 1 (L = ln(-p^2) = 0).
"""
import sympy as sp
import itertools
from bm import (GAM, GAMLOW, PR, slash, levi_up, R1, L2, LK, U2, UK, FLD, EPS, loop1,
                vadd, vscale, vmul, series_of)

A, B, pi_ = sp.symbols('A B pi_')
pbar = [pi_, 0, 0, 0]
kbar = [A, B, 0, 0]
METRIC = [1, -1, -1, -1]


def _proj():
    T1 = 0
    T2 = 0
    q = [pbar[m] - kbar[m] for m in range(4)]
    qs = slash(q)
    ps = slash(pbar)
    for rho, nu, mu, s in itertools.permutations(range(4)):
        eps = levi_up(rho, nu, mu, s)*METRIC[s]*kbar[s]
        if eps == 0:
            continue
        Nmu = GAMLOW[nu]*qs*GAMLOW[rho]*PR*eps
        T1 += (GAMLOW[mu]*Nmu).trace()
        T2 += (ps*Nmu).trace()*METRIC[mu]*pbar[mu]
    T2 = T2/(-1)                      # / pbar^2 with pbar^2 = pi^2 = -1 (set below)
    return sp.expand(sp.I*T1), sp.expand(sp.I*T2)


def _to_ring(P):
    """poly in A,B,pi_ -> R1 with L2=k^2, LK=-(k.p) (k -> -k, D_{p-k} -> D_{k+p}), U2=khat^2."""
    P = sp.Poly(sp.expand(P), A, B, pi_)
    KP = -LK
    kbar2 = L2 - U2
    out = R1.zero
    from math import comb
    for (i, j, m), c in P.terms():
        assert j % 2 == 0
        c = FLD.from_expr(sp.nsimplify(c))
        jj = j//2
        for t in range(jj + 1):
            n = i + 2*t                      # A^n pi^m with A = KP/pi
            mm = m - n
            assert mm % 2 == 0
            coef = c*comb(jj, t)*(-1)**(jj - t)
            out += coef*KP**n*kbar2**(jj - t)*FLD(-1)**(mm//2) if mm >= 0 else \
                coef*KP**n*kbar2**(jj - t)*FLD(-1)**(-mm//2)
    return out


T1r, T2r = None, None


def proj_rings():
    global T1r, T2r
    if T1r is None:
        T1, T2 = _proj()
        T1r, T2r = _to_ring(T1.subs(pi_**2, -1) if False else T1), _to_ring(T2)
    return T1r, T2r


def upoly(val):
    """value dict with FLD coefficients polynomial in u -> {n: value dict}"""
    out = {}
    for key, r in val.items():
        num, den = r.numer, r.denom
        assert all(m[1] == 0 for m in den.monoms()), "u in denominator"
        for (pe, pu), c in num.terms():
            out.setdefault(pu, {})
            term = FLD(c)*FLD(sp.Symbol('e'))**pe if False else None
    return out


def split_u(val):
    """value dict -> {n: value dict} for powers u^n."""
    import sympy as sp
    out = {}
    for key, r in val.items():
        ex = sp.together(r.as_expr())
        num, den = sp.fraction(ex)
        us = sp.Symbol('u')
        assert not den.has(us), den
        pol = sp.Poly(sp.expand(num), us)
        for (n,), c in pol.terms():
            out.setdefault(n, {})
            out[n] = vadd(out[n], {key: FLD.from_expr(c/den)})
    return out


def outer(Kn, jeps):
    """Kn: {n: value dict}; returns (x, y) value dicts."""
    T1, T2 = proj_rings()
    I1, I2 = {}, {}
    for n, kv in Kn.items():
        f = FLD(-1)**n               # (khat^2/k^2)^n = U2^n (-1)^n / D_k^n
        v1 = loop1(T1*U2**n, (2 + n, jeps), (1, 0), FLD(0))
        v2 = loop1(T2*U2**n, (2 + n, jeps), (1, 0), FLD(0))
        I1 = vadd(I1, vscale(vmul(kv, v1), f))
        I2 = vadd(I2, vscale(vmul(kv, v2), f))
    # [x g + y p pslash/p^2]P_R: T1 = 8x+2y, T2 = 2(x+y)  (times the factor i already in T)
    xv = vscale(vadd(I1, I2, -1), FLD(1)/6)
    yv = vadd(vscale(I2, FLD(1)/2), xv, -1)
    return xv, yv
