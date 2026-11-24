"""Track J8b core: parametric integrand of the gamma5-even two-loop photon self-energy of theory B, 4D external
photons, Feynman gauge, and of the one-loop function (pilot / delta-omega counterterm graph).

Units: e = 1; Pi is given in units of (1/16 pi^2) per loop, i.e. pit1 = 16 pi^2 pi^(1), pit2 = (16 pi^2)^2 pi^(2),
with Pi^{mu nu} = (p^2 delta - p p) pi and pi extracted with the projector (delta_{mu nu} - 4 p_mu p_nu/p^2)/(3 p^2),
which removes the (zero, by Theorem 1) delta^{mu nu} constant algebraically, point by point in the parameters.

Two loops (sequence s, polarization typ), density in (t_1..t_4, s_ph):
   (16pi^2)^2 Pi = (+1) (1/2) det(M)^{-2} e^{-p^2 Q} R^n (4 pi A)^{-n/2} sum_{a,b} Ntr_ab(mu, c, p^2) Khat_ab,
   Khat_ab = sum_m P_ab,m(u, v, w, n) (2 w A)^{-m} (n/2)_m,   A = s_ph + phi/(2w),
(+1) = (ie)^4; (1/2) = even part of the Weyl trace; Ntr = 4D trace after the Gaussian (l, k) average (j8_traces).
One loop: (16pi^2) Pi = (-1) (1/2) T^{-2} e^{-p^2 t1 t2/T} sum_a N_a (-d/dT)^{a/2} R1^n,  R1 = coth(wT).
All functions accept complex n (complex-step n-derivatives).
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import os
import numpy as np
import sympy as sp

import j8_traces as TR
import j8_transverse as TV

HERE = os.path.dirname(os.path.abspath(__file__))
SYM = sp.symbols('mu1 mu2 mu3 mu4 c11 c21 c22')
pp_s = sp.Symbol('pp')


def _form_to_sympy(expr):
    e = expr.replace('i_', 'I').replace('^', '**')
    loc = {str(s): s for s in SYM}
    loc['pp'] = pp_s
    loc['I'] = sp.I
    return sp.sympify(e, locals=loc)


_POLY = {}


def poly_tables(seq, typ, proj='P'):
    """{(a,b): [f_k]} with G_ab = S_ab - 4 L_ab/pp (proj 'P'), S_ab ('S') or L_ab/pp ('L'),
    G_ab = sum_k f_k(mu,c) pp^k, f_k numpy callables."""
    key = (seq, typ, proj)
    if key in _POLY:
        return _POLY[key]
    S = TR.parse(TR.run(seq, typ, 'S'))
    L = TR.parse(TR.run(seq, typ, 'L'))
    out = {}
    for ab in sorted(set(S) | set(L)):
        cS = {'P': 1, 'S': 1, 'L': 0}[proj]; cL = {'P': -4, 'S': 0, 'L': 1}[proj]
        g = sp.expand(cS * _form_to_sympy(S.get(ab, '0')) + cL * _form_to_sympy(L.get(ab, '0')) / pp_s)
        pol = sp.Poly(g, pp_s)
        fk = {}
        for (k,), c in zip(pol.monoms(), pol.coeffs()):
            fk[k] = sp.lambdify(SYM, c, 'numpy')
        out[ab] = fk
    _POLY[key] = out
    return out


oA_s, oB_s, D_s = sp.symbols('oA oB D', positive=True)
_PT = {}


def _stable(c):
    """Rewrite a rational function c(u, v) as N(oA, oB) / (const u^a v^b (1-uv)^k (1+uv)^l), with oA = 1-u,
    oB = 1-v, D = 1-uv passed separately (computed without cancellation), N expanded in oA, oB."""
    u, v = TV.u, TV.v
    num, den = sp.fraction(sp.cancel(sp.together(c)))
    num = sp.expand(num); den = sp.expand(den)
    k = l = 0
    while True:
        q, r = sp.div(sp.Poly(den, u, v), sp.Poly(1 - u * v, u, v))
        if r.is_zero:
            den = q.as_expr(); k += 1
        else:
            break
    while True:
        q, r = sp.div(sp.Poly(den, u, v), sp.Poly(1 + u * v, u, v))
        if r.is_zero:
            den = q.as_expr(); l += 1
        else:
            break
    rest = sp.factor(den)
    Nexp = sp.expand(num.subs({u: 1 - oA_s, v: 1 - oB_s}))
    restexp = rest.subs({u: 1 - oA_s, v: 1 - oB_s})
    return Nexp / (restexp * D_s ** k * (2 - D_s) ** l)


def ptab(typ, a, b):
    """{m: callable(oA, oB, D, w, n)} for P_ab,m (coefficient of lam^m in W/W0), in a cancellation-free form."""
    key = (typ, a, b)
    if key not in _PT:
        P = TV.P(typ, a, b)
        d = {}
        for m, c in P.items():
            d[m] = sp.lambdify((oA_s, oB_s, D_s, TV.w, TV.n), _stable(c), 'numpy')
        _PT[key] = d
    return _PT[key]


def gaussian(seq, t, s):
    """t: (4, N) fermion proper times, s: (N,) photon.  Returns det, Q, mu (4,N), c11, c21, c22, tA, tB."""
    al, be, arc = TR.coeffs(TR.SEQS[seq])
    al = np.array(al, float)[:, None]; be = np.array(be, float)[:, None]
    M11 = t.sum(0); M12 = (t * al).sum(0); M22 = (t * al ** 2).sum(0) + s
    isA0 = np.array([x == 'A' for x in arc])
    assert np.all((al[:, 0] == 1) == isA0)               # q_j carries +k exactly on arc A
    tA0 = t[isA0].sum(0); tB0 = t[~isA0].sum(0)
    det = tA0 * tB0 + (tA0 + tB0) * s                    # = M11 M22 - M12^2 without cancellation
    B1 = (t * be).sum(0); B2 = (t * al * be).sum(0)
    i11, i12, i22 = M22 / det, -M12 / det, M11 / det
    L1 = -(i11 * B1 + i12 * B2); L2 = -(i12 * B1 + i22 * B2)
    mu = L1[None, :] + al * L2[None, :] + be
    t0, t1, t2, t3 = t
    Fp = {'SE1': t0 * (s * (t1 + t2 + t3) + t1 * t2 + t2 * t3),
          'SE2': t3 * (s * (t0 + t1 + t2) + t0 * t1 + t1 * t2),
          'CR': s * (t0 + t1) * (t2 + t3) + t0 * t1 * (t2 + t3) + t2 * t3 * (t0 + t1)}[seq]
    Q = Fp / det                                          # = sum t be^2 + B.L, positive form (sympy-derived)
    S11, S12, S22 = 0.5 * i11, 0.5 * i12, 0.5 * i22
    c11 = np.sqrt(S11); c21 = S12 / c11; c22 = np.sqrt(0.5 / M22)        # S22 - c21^2 = 1/(2 M22)
    isA = np.array([x == 'A' for x in arc])
    tA = t[isA].sum(0); tB = t[~isA].sum(0)
    return det, Q, mu, c11, c21, c22, tA, tB


def twoloop(seq, typ, t, s, pp, w, n, deriv=True, proj='P'):
    """Two-loop density.  Returns (pi_density, zdz_pi_density) in units (16pi^2)^-2 (complex if n complex)."""
    det, Q, mu, c11, c21, c22, tA, tB = gaussian(seq, t, s)
    if FLAT['on']:
        return _twoloop_flat(seq, typ, det, Q, mu, c11, c21, c22, s, pp, n, deriv, proj)
    oA = -np.expm1(-2 * w * tA); oB = -np.expm1(-2 * w * tB)
    omuv = oA + oB - oA * oB
    phi = oA * oB / omuv
    A = s + phi / (2 * w)
    R = (2 - oA - oB + oA * oB) / omuv
    pref = 0.5 / det ** 2 * np.exp(n * np.log(R) - 0.5 * n * np.log(4 * np.pi * A))
    args = (mu[0], mu[1], mu[2], mu[3], c11, c21, c22)
    F = 0.0; Fp = 0.0                      # F(pp) and pp F'(pp)
    for ab, fk in poly_tables(seq, typ, proj).items():
        Pm = ptab(typ, ab[0], ab[1])
        if not Pm:
            continue
        Kh = 0.0
        for m, fn in Pm.items():
            Kh = Kh + fn(oA, oB, omuv, w, n) * (2 * w * A) ** (-m) * _poch(n / 2, m)
        for k, f in fk.items():
            val = f(*args) * pp ** k
            F = F + val * Kh
            Fp = Fp + k * val * Kh
    E = np.exp(-pp * Q)
    pi_d = pref * E * F / (3 * pp)
    if not deriv:
        return pi_d
    zd = pref * E / (3 * pp) * (Fp - F - pp * Q * F)
    return pi_d, zd


FLAT = {'on': False}


def _twoloop_flat(seq, typ, det, Q, mu, c11, c21, c22, s, pp, n, deriv, proj):
    """Control ('brane' / omega -> infinity corner): 4D fermion on a brane, bulk photon; the k-hat integral is the
    only regulator (analytic regularization of the photon line): transverse factor 1 for (a,b) = (0,0), EE only."""
    zero = 0.0 * s + 0.0 * n
    if typ != 'EE':
        return (zero, zero) if deriv else zero
    pref = 0.5 / det ** 2 * np.exp(-0.5 * n * np.log(4 * np.pi * s))
    args = (mu[0], mu[1], mu[2], mu[3], c11, c21, c22)
    F = 0.0; Fp = 0.0
    for k, f in poly_tables(seq, typ, proj)[(0, 0)].items():
        val = f(*args) * pp ** k
        F = F + val; Fp = Fp + k * val
    E = np.exp(-pp * Q)
    pi_d = pref * E * F / (3 * pp)
    if not deriv:
        return pi_d
    return pi_d, pref * E / (3 * pp) * (Fp - F - pp * Q * F)


# ------------------------------------------------------------------ one loop
def _poch(z, m):
    out = 1.0
    for j in range(m):
        out = out * (z + j)
    return out


def oneloop(x, T, pp, w, n):
    """One-loop density in (x, T) (dt1 dt2 = T dT dx), units 1/16pi^2.  Returns (pi, z d_z pi) densities.
    Traces (projected): tr4[g^mu (-i q1) g^nu (-i q2)] -> S: 8 q1.q2 ; DD^2 term: S: 16 H.
    With L = p_mu p_nu: L: tr[p (-i q1) p (-i q2)] = -[2 (p.q1)(p.q2) - pp q1.q2] 4 ; DD^2: 4 pp H.
    """
    t1 = x * T; t2 = (1 - x) * T
    # Gaussian: q1 = l, q2 = l + p ; mean l0 = -t2/T p ; cov 1/(2T)
    m1 = -t2 / T; m2 = 1 - t2 / T; cv = 0.5 / T
    # <q1.q2> = m1 m2 pp + 4 cv ; <(p.q1)(p.q2)> = m1 m2 pp^2 + pp cv
    # S - 4L/pp: 8<q1.q2> + 16H - 4/pp * ( -4[2<p.q1 p.q2> - pp<q1.q2>] + 4 pp H )
    #   = 8<q1q2> + 16H + 32<pq1 pq2>/pp - 16<q1q2> - 16H = -8<q1q2> + 32<pq1pq2>/pp
    #   -> H drops; = -8(m1m2 pp + 4cv) + 32(m1 m2 pp + cv) = 24 m1 m2 pp
    # transverse trace for the (0,0) pattern: Tr e^{-T H} = R1^n
    R1 = 1 / np.tanh(w * T)
    trans = np.exp(n * np.log(R1))
    F = 24 * m1 * m2 * pp                   # coefficient of pp^1 only
    pref = -0.5 / T ** 2 * T                 # (-1)(1/2) T^-2 x Jacobian T
    E = np.exp(-pp * t1 * t2 / T)
    pi_d = pref * trans * E * F / (3 * pp)
    # F = c pp -> pp F' - F = 0 ; zdz = pref trans E/(3pp) (-pp Q F)
    zd = pref * trans * E / (3 * pp) * (-pp * (t1 * t2 / T) * F)
    return pi_d, zd
