"""
Referee outer loop: open right-handed line with two photons on the blob at (k,-k,0).
  i Gamma^mu(p,p,0) = i a^(L+1) e Y^2 TrY^(2L+1) [x gbar^mu + y pbar^mu pbarslash/pbar^2] P_R,
  [x gbar^mu + y ...] P_R = i Int[dk] K(k) N^mu /(D_{p-k} D_k^2)     (re-derived),
  N^mu = gbar_nu (pbarslash - kbarslash) gbar_rho P_R epsbar^{rho nu mu s} kbar_s.
K(k) = sum_n K_n u^n (-k^2)^(-j e),  u = khat^2/k^2 = 1 - kbar^2/k^2.
Method: traces fitted to invariants (kbar.p, kbar^2) numerically; kbar^2 = (k.p)^2/p^2 + k_perp^T Pbar k_perp
with <(k_perp^T Pbar k_perp)^m> = (k_perp^2)^m prod_i (3+2i)/(d-1+2i)  (Pbar: 3-dim bar space orthogonal to p).
No hat moments of k are used.  p four-dimensional, -p^2 = 1.
"""
import itertools
import numpy as np
import sympy as sp
from sympy.polys.rings import ring
from ref_engine import FLD, e, u, G1, vadd, vscale
from blob import GU, ETA, PR, slash, levi_low, dot4


def levi_up(a, b, c, d):
    return int(sp.LeviCivita(a, b, c, d))


def traces(p, kb):
    """T1 = Tr[gbar_mu N^mu], T2 = pbar_mu Tr[pbarslash N^mu]/pbar^2 for numeric 4-vectors."""
    kl = [ETA[m]*kb[m] for m in range(4)]
    q = [p[m] - kb[m] for m in range(4)]
    qs = slash(q); ps = slash(p)
    T1 = 0; T2 = 0
    p2 = dot4(p, p)
    for rho, nu, mu, s in itertools.permutations(range(4)):
        ep = levi_up(rho, nu, mu, s)*kl[s]
        if ep == 0:
            continue
        Nmu = (GU[nu]*ETA[nu])@qs@(GU[rho]*ETA[rho])@PR*ep      # gamma_nu ... gamma_rho, upper mu
        T1 += np.trace((GU[mu]*ETA[mu])@Nmu)
        T2 += np.trace(ps@Nmu)*ETA[mu]*p[mu]/p2
    return T1, T2


def fit_traces():
    rng = np.random.default_rng(3)
    rows, r1, r2 = [], [], []
    for _ in range(12):
        p = rng.normal(size=4); kb = rng.normal(size=4)
        kp = dot4(kb, p); kk = dot4(kb, kb); pp = dot4(p, p)
        T1, T2 = traces(list(p), list(kb))
        rows.append([kp, kk, kp**2/pp]); r1.append(T1); r2.append(T2)
    A = np.array(rows)
    c1 = np.linalg.lstsq(A, np.array(r1), rcond=None)[0]
    c2 = np.linalg.lstsq(A, np.array(r2), rcond=None)[0]
    res = []
    c1 = 1j*c1; c2 = 1j*c2          # X^mu = i Int ...: include the i here
    r1 = [1j*x for x in r1]; r2 = [1j*x for x in r2]
    for c in (c1, c2):
        assert np.allclose(c.imag, 0, atol=1e-9) and np.allclose(c.real, np.round(c.real*2)/2, atol=1e-9), c
        res.append([sp.Rational(int(round(x.real*2)), 2) for x in c])
    # check residual
    for c, r in zip(res, (r1, r2)):
        pred = A@np.array([float(x) for x in c])
        assert np.allclose(pred, np.array(r), atol=1e-8)
    return res


_TC = None


def outer(Kval, j):
    """Kval: value dict (coefficients polynomial in u). returns (x, y) value dicts at -p^2=1."""
    global _TC
    if _TC is None:
        _TC = fit_traces()
    (a1, b1, c1), (a2, b2, c2) = _TC
    R, C, B, Dk, Dp, iDk = ring("C,B,Dk,Dp,iDk", FLD.to_domain())
    # p^2 = -1 ; T = a kp + b kbar^2 + c kp^2/p^2
    T1 = C*FLD(a1) + B*FLD(b1) - C**2*FLD(c1)
    T2 = C*FLD(a2) + B*FLD(b2) - C**2*FLD(c2)
    X = (T1 - T2)*(FLD(1)/6)
    Yv = T2*(FLD(1)/2) - X
    NDIM = 3 - 2*FLD(e)
    out = {}
    # K_n u^n with u = 1 - kbar^2/k^2 = 1 + B/Dk  (k^2 = -Dk)
    for key, r in Kval.items():
        num, den = r.numer, r.denom
        rnum = sp.Poly(sp.sympify(num.as_expr()), sp.Symbol('u'))
        assert not sp.sympify(den.as_expr()).has(sp.Symbol('u'))
        for (n,), cu in rnum.terms():
            coef = FLD.from_expr(cu)/den
            un = (1 + B*iDk)**n
            for lab, Tpol in (("x", X), ("y", Yv)):
                P = Tpol*un
                # average B = -C^2 + Q, <Q^m> = (kperp^2)^m rho_m, kperp^2 = k^2 - C^2/p^2 = -Dk + C^2
                acc = R.zero
                for mon, c in P.terms():
                    mC, mB, mDk, mDp, miD = mon
                    Bexp = R.zero
                    for m in range(mB + 1):
                        rho = FLD(1)
                        for i in range(m):
                            rho = rho*(3 + 2*i)/(NDIM + 2*i)
                        Bexp += sp.binomial(mB, m)*(-C**2)**(mB - m)*(-Dk + C**2)**m*rho
                    acc += c*C**mC*Bexp*Dk**mDk*iDk**miD
                # C = (Dp - 1 - Dk)/2
                acc2 = R.zero
                for mon, c in acc.terms():
                    mC, mB, mDk, mDp, miD = mon
                    acc2 += c*((Dp - 1 - Dk)*(FLD(1)/2))**mC*Dk**mDk*iDk**miD
                val = {}
                for mon, c in acc2.terms():
                    mC, mB, mDk, mDp, miD = mon
                    assert mC == 0 and mB == 0
                    ak = 2 + miD - mDk
                    g = G1(ak, j, 1 - mDp, 0)
                    if g:
                        val = vadd(val, vscale(g, c))
                # times i * (prefactor i from X^mu = i Int): traces were computed with explicit matrices
                # without the i, so multiply by i: the T's are real -> handled by caller via real check
                val = {kk: vv*coef for kk, vv in val.items()}
                val = {(kk_mul(key, kk)): vv for kk, vv in val.items()}
                out.setdefault(lab, {})
                out[lab] = vadd(out[lab], val)
    return out.get("x", {}), out.get("y", {})


def kk_mul(k1, k2):
    from ref_engine import kmul
    return kmul(k1, k2)
