#!/usr/bin/env python3
"""refJ4b r6: soft region (l ~ p) of V to subleading power p^6/mu^2; its pole must cancel the p^6 pole of the
hard group found in r5 (expansion-by-regions consistency of the fixed-mode amplitude beyond the p^4 term)."""
src = open('r1_rule.py').read()
exec(src[:src.index('# ================= one-loop inputs')])
Dd = 4 - 2*dl
X = sp.Symbol('X')   # khat.lhat : (k-l)^2 = K - 2(kbar.lbar + khat.lhat) + l^2 ; l soft, k at fixed mode
def bubble_soft(poly):
    """int d^dl poly(lp, ll, X)/(l^2 (l+p)^2): shift l = l' - y p (no hat shift), X = l'hat.khat independent
    of the 4D components; E[X^2m] = (2m-1)!! h^m."""
    P = sp.Poly(sp.expand(poly), X)
    out = {}
    for (m2,), cX in P.terms():
        if m2 % 2: continue
        m = m2//2
        fac = (sp.factorial2(m2 - 1) if m else 1)*h**m
        sub = {lp: u - y*pp, kl: v - y*kp, ll: w - 2*y*u + y**2*pp}
        Q = sp.Poly(sp.expand(cX.subs(sub, simultaneous=True)), u, v, w, y)
        A = B = 1; N = 2
        for (a, b, c, mm), C in Q.terms():
            if (a + b) % 2: continue
            s_ = (a + b)//2 + c + m
            mom = gauss(a, b, c, 'p', 'k', pp, kp, kk)*fac
            den = sp.Integer(1)
            for i in range(s_): den *= (d + 2*i)
            val = (sp.Integer(-1)**(N + s_) * Gr(s_ + 2, -e)/Gr(2, -e) * Gr(N - s_ - 2, e)
                   * Gr(A + 2 + s_ - N, -e) * Gr(B + mm + 2 + s_ - N, -e) / Gr(N + mm + 4 + 2*s_ - 2*N, -2*e))
            ei = 2 + s_ - N
            out[ei] = out.get(ei, 0) + C*mom*val/den
    return out
def soft(num, aKP, aQ, order):
    """hard lines k (power 1), k+p (aKP), q=k-l (aQ) expanded in soft (l,p); soft lines l, l+p exact."""
    numt = sp.expand(num.subs({X: t*X, kl: t*kl, kp: t*kp, ll: t**2*ll, lp: t**2*lp, pp: t**2*pp}, simultaneous=True))
    tot = 0
    for pK, bK in taylor(aKP, 2*kp, order):
        for pQ, bQ in taylor(aQ, -2*(kl + X), order):
            pQ = pQ.subs(pp, ll)        # taylor() uses t^2 pp as the quadratic term: for q it is t^2 ll
            ex = sp.expand(numt*pK*pQ).coeff(t, order)
            if ex == 0: continue
            Kp = 1 + bK + bQ
            nav = kavg(ex, Dd)
            for ei, cf_ in bubble_soft(nav).items():
                tot += sp.Integer(-1)**Kp*outer(sp.expand(cf_*(-pp)**ei), Kp, 0, Dd)
    return tot
for order in (4, 6):
    s = soft(h*TR['Vg'], 1, 1, order) + soft(-gx*h*TR['Vx'], 1, 2, order)
    x = sp.cancel(-sp.Rational(1, 2)*s/pp**(order//2))
    res = sp.limit(dl*x, dl, 0)
    if res != 0: say('delta pole!', res)
    c = ser(sp.limit(x, dl, 0))
    say('V soft p^%d coefficient (x (-p^2)^-eps): %s' % (order, nice(c)))
