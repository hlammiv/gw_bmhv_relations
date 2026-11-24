"""Referee (Track L2 vertices): independent two-loop computation, GENERAL xi, of the nested (fermion-loop insertion)
two-point functions in both schemes:
   fermion self-energy, colour C_2 S_2;   ghost self-energy, colour C_A S_2.
Each is  (one-loop outer integral) o (gluon line dressed with the one-loop fermion-loop self-energy Pi + one-loop
gluon counterterms), so everything reduces to massless one-loop G-functions; no code of calc/trackL2 is used.

Inner loop (q = gluon momentum, d-dimensional with qhat != 0): Pi^{rs}(q) computed analytically from
  1/2 tr[g^r kslash g^s (k+q)slash]  (NDR, all d-dim)   or   1/2 tr_4[gbar^r kbarslash gbar^s (kbar+qbar)slash] (BMHV),
normalised so that the NDR pole is +(2/3)/eps (q^2 delta - q q)  [Gamma_GG = K + Pi, K = D^{-1}].
Counterterms (2004.14398): NDR -(2/3 eps)(q^2 delta - qq);  BMHV -(2/3 eps)(qbar^2 gbar - qbar qbar) [checked = pole of
the 4-dim part], evanescent -(pole remainder) [checked to be -(1/3 eps) qhat^2 gbar], finite
(1/6)(5 (qbar^2 gbar - qbar qbar) - 2 qbar^2 gbar)  (all barred, as in KS/L and the author).
Dressed propagator correction  -D Pi D,  D = (delta - (1-xi) q q / q^2)/q^2.
Outer: fermion  s = tr[pslash g_r (p+q)slash g_s] T^{rs} / (4 p^2)  (BMHV: 4-dim gammas, 1/2 from P_R / 2 from norm);
       ghost    g = (p+q)_r p_s T^{rs} / p^2.
Normalisation of the outer functions fixed by the one-loop NDR poles (+xi/eps fermion, (xi-3)/(4 eps) ghost).
qhat^2 in the outer integral: <(qhat^2)^n> = (q_perp^2)^n ((d-4)/2)_n/((d-1)/2)_n, q_perp^2 = q^2 - (q.p)^2/p^2.
Measure: e^{eps gamma_E} d^dq/pi^{d/2} per loop; p^2 = 1 and L = ln(p^2/mu^2) (Euclidean) restored from (p^2)^{-n eps}.
"""
import sympy as sp

e, xi, Lg = sp.symbols('eps xi L')
d = 4 - 2 * e
Q2, QB2, QP, PQ2 = sp.symbols('Q2 QB2 QP PQ2')       # q^2, qbar^2, q.p, (p+q)^2 ; p^2 = 1
ORDER = 1      # keep up to eps^0 in the final result


# ---------------------------------------------------------------- tensors
# rank-2 tensor: dict over keys 'del','gb', ('q','q'), ('q','b'), ('b','q'), ('b','b')   (b = qbar)
def tadd(*ts):
    out = {}
    for t in ts:
        for k, v in t.items():
            out[k] = out.get(k, 0) + v
    return out


def tscale(t, c):
    return {k: c * v for k, v in t.items()}


def vdot(u, v):
    """dot of vectors u,v in {'q','b'}"""
    if u == 'q' and v == 'q':
        return Q2
    return QB2


def mvec(m, v):
    """metric m in {'del','gb'} acting on vector v -> vector"""
    if m == 'del':
        return v
    return 'b'


def tmul(A, B):
    """(A B)^{rs} = A^{r t} B_t^{s}"""
    out = {}
    for ka, va in A.items():
        for kb, vb in B.items():
            c = va * vb
            if isinstance(ka, str) and isinstance(kb, str):
                k = 'gb' if 'gb' in (ka, kb) else 'del'
                out[k] = out.get(k, 0) + c
            elif isinstance(ka, str):         # metric * (u v)
                k = (mvec(ka, kb[0]), kb[1])
                out[k] = out.get(k, 0) + c
            elif isinstance(kb, str):         # (u v) * metric
                k = (ka[0], mvec(kb, ka[1]))
                out[k] = out.get(k, 0) + c
            else:                             # (u v)(w z) = (v.w) u z
                k = (ka[0], kb[1])
                out[k] = out.get(k, 0) + c * vdot(ka[1], kb[0])
    return {k: sp.together(v) for k, v in out.items()}


def D_gl():
    return {'del': 1 / Q2, ('q', 'q'): -(1 - xi) / Q2 ** 2}


# ---------------------------------------------------------------- inner loop: Pi in units of (q^2)^{-eps} G(1,1)
def Pi_loop(sch):
    if sch == 'N':
        # 1/2 * 4 [2 I(kk) - qq - delta (I(k^2) + I(k.q))] with I(kk) = d/(4(d-1)) qq - q^2/(4(d-1)) delta, I(k^2)=0,
        # I(k.q) = -q^2/2
        Ikk = {('q', 'q'): d / (4 * (d - 1)), 'del': -Q2 / (4 * (d - 1))}
        t = tadd(tscale(Ikk, 2), {('q', 'q'): -1}, {'del': Q2 / 2})
        return tscale(t, 2)
    # BMHV: barred projections
    Ikk = {('b', 'b'): d / (4 * (d - 1)), 'gb': -Q2 / (4 * (d - 1))}
    Ikb2 = d / (4 * (d - 1)) * QB2 - 4 * Q2 / (4 * (d - 1))
    t = tadd(tscale(Ikk, 2), {('b', 'b'): -1}, {'gb': -(Ikb2 - QB2 / 2)})
    return tscale(t, 2)


def KT(sch):
    if sch == 'N':
        return {'del': Q2, ('q', 'q'): -1}
    return {'gb': QB2, ('b', 'b'): -1}


def Pi_ct(sch):
    """counterterm tensors (no (q^2)^-eps): returns (singular coefficient of 1/eps, finite)"""
    if sch == 'N':
        return tscale(KT('N'), -sp.Rational(2, 3)), {}
    sing = tadd(tscale(KT('B'), -sp.Rational(2, 3)), {'gb': -sp.Rational(1, 3) * (Q2 - QB2)})
    fin = tadd(tscale(KT('B'), sp.Rational(5, 6)), {'gb': -sp.Rational(1, 3) * QB2})
    return sing, fin


# ---------------------------------------------------------------- outer contractions
def outer(sch, kind, T):
    """scalar integrand (without 1/(p+q)^2) from tensor T^{rs}"""
    pa = 1 + QP                         # p.(p+q)
    res = 0
    for k, v in T.items():
        if kind == 'f':
            if sch == 'N':
                if k == 'del':
                    c = -4 * (d - 2) * pa
                elif k == 'gb':
                    raise ValueError
                else:
                    u, w = k
                    # tr[pslash u a w] = 4[(p.u)(a.w) - (p.a)(u.w) + (p.w)(u.a)], a = p+q
                    pu = QP
                    aw = QP + vdot('q', w)
                    ua = QP + vdot(u, 'q')
                    res += v * 4 * (pu * aw - pa * vdot(u, w) + QP * ua) / 4
                    continue
            else:
                # barred gammas: delta, gb -> gb ; q, b -> b ; abar = p + qbar
                if isinstance(k, str):
                    c = -8 * pa
                else:
                    aw = QP + QB2
                    res += v * 4 * (QP * aw - pa * QB2 + QP * aw) / 4
                    continue
            res += v * c / 4
        else:
            # ghost: (p+q)_r p_s T^{rs}
            if isinstance(k, str):
                c = 1 + QP
            else:
                u, w = k
                c = (QP + vdot(u, 'q')) * QP
            res += v * c
    return sp.together(res)


# ---------------------------------------------------------------- integration
_gcache = {}


def Gser(a0, n, b, nloops_meas):
    """series in eps of G(a0 + n eps, b) (times e^{eps gamma}) up to needed order"""
    key = (a0, n, b)
    if key in _gcache:
        return _gcache[key]
    if b <= 0 or (n == 0 and a0 <= 0):
        _gcache[key] = 0
        return 0
    a = a0 + n * e
    h = d / 2
    G = sp.gamma(h - a) * sp.gamma(h - b) * sp.gamma(a + b - h) / (sp.gamma(a) * sp.gamma(b) * sp.gamma(d - a - b))
    G = G * sp.exp(e * sp.EulerGamma)
    s = sp.series(G, e, 0, 3).removeO()
    _gcache[key] = sp.expand(s)
    return _gcache[key]


def poch(x, n):
    r = sp.Integer(1)
    for i in range(n):
        r *= (x + i)
    return r


def integrate(S, n):
    """Int (q^2)^{-n eps} S(Q2,QB2,QP) / (p+q)^2 ; returns sympy expression in eps (Laurent, truncated)"""
    S = sp.together(S)
    num, den = sp.fraction(S)
    den = sp.factor(den)
    # den must be (rational in eps) * Q2^M
    M = sp.degree(den, Q2)
    cden = sp.cancel(den / Q2 ** M)
    assert not cden.has(Q2) and not cden.has(QB2) and not cden.has(QP), den
    P = sp.Poly(sp.expand(num), Q2, QB2, QP)
    acc = {}
    for (i, m, j), c in P.terms():
        # QB2^m = sum_k binom(m,k) Q2^(m-k) (-QH2)^k ; QH2^k -> (Q2 - QP^2)^k c_k
        for kk in range(m + 1):
            ck = poch((d - 4) / 2, kk) / poch((d - 1) / 2, kk)
            expr = sp.binomial(m, kk) * (-1) ** kk * ck * Q2 ** (i + m - kk) * (Q2 - QP ** 2) ** kk * QP ** j
            expr = sp.expand(expr)
            P2 = sp.Poly(expr, Q2, QP)
            for (u, w), c2 in P2.terms():
                # QP^w = ((PQ2 - Q2 - 1)/2)^w
                P3 = sp.Poly(sp.expand(((PQ2 - Q2 - 1) / 2) ** w), Q2, PQ2)
                for (u3, v3), c3 in P3.terms():
                    a0 = M - u - u3
                    b = 1 - v3
                    if b <= 0 or (n == 0 and a0 <= 0):
                        continue
                    acc[(a0, b)] = acc.get((a0, b), 0) + c * c2 * c3
    tot = 0
    for (a0, b), cc in acc.items():
        cc = sp.factor(sp.cancel(sp.together(cc / cden)))
        if cc == 0:
            continue
        tot += sp.series(cc, e, 0, 3).removeO() * Gser(a0, n, b, 1)
    return sp.expand(tot)


def laurent(x, order=0):
    x = sp.expand(sp.series(sp.expand(x), e, 0, order + 1).removeO())
    return x


def run(sch, kind):
    Dg = D_gl()
    # one loop
    one = integrate(outer(sch, kind, Dg), 0)
    # two loop: loop part
    Pl = Pi_loop(sch)
    T_loop = tscale(tmul(tmul(Dg, Pl), Dg), -1)
    G11 = Gser(1, 0, 1, 1)
    two_loop = integrate(outer(sch, kind, T_loop), 1) * G11
    sing, fin = Pi_ct(sch)
    T_s = tscale(tmul(tmul(Dg, sing), Dg), -1)
    two_ct = integrate(outer(sch, kind, T_s), 0) / e
    if fin:
        T_f = tscale(tmul(tmul(Dg, fin), Dg), -1)
        two_ct += integrate(outer(sch, kind, T_f), 0)
    return one, two_loop, two_ct


def main():
    out = {}
    # check of the inner loop: pole structure and one-loop finite B-N
    for sch in ('N', 'B'):
        Pl = Pi_loop(sch)
        G11 = Gser(1, 0, 1, 1)
        print('Pi_loop', sch, {k: sp.factor(v) for k, v in Pl.items()})
    PB = Pi_loop('B')
    G11 = Gser(1, 0, 1, 1)
    pole = {k: sp.factor(sp.limit(v * e * G11, e, 0)) for k, v in PB.items()}
    print('BMHV Pi pole tensor:', pole, ' expected 2/3 (qb^2 gb - qb qb) + 1/3 (Q2 - QB2) gb')
    for kind, nm in (('f', 'fermion C_2 S_2'), ('g', 'ghost C_A S_2')):
        for sch in ('N', 'B'):
            one, tl, tc = run(sch, kind)
            out[kind, sch] = (one, tl, tc)
        # normalisation from one-loop NDR pole
        oneN = out[kind, 'N'][0]
        resN = sp.limit(oneN * e, e, 0)
        target = xi if kind == 'f' else (xi - 3) / 4
        c1 = sp.simplify(target / resN)
        print('\n===', nm, ': normalisation c =', c1)
        for sch in ('N', 'B'):
            one, tl, tc = out[kind, sch]
            s1 = laurent(c1 * one * sp.exp(-e * Lg), 0)
            s2 = laurent(c1 * (tl * sp.exp(-2 * e * Lg) + tc * sp.exp(-e * Lg)), 0)
            s1 = sp.collect(sp.expand(s1), e)
            print('  %s one loop :' % sch, sp.simplify(s1))
            s2c = sp.collect(sp.expand(s2), [e, Lg], sp.factor)
            print('  %s two loops:' % sch, s2c)
            out[kind, sch, 'res'] = (s1, s2)
        dif = sp.collect(sp.expand(out[kind, 'B', 'res'][1] - out[kind, 'N', 'res'][1]), [e, Lg], sp.factor)
        print('  B - N two loops:', dif)
    return out


if __name__ == '__main__':
    main()
