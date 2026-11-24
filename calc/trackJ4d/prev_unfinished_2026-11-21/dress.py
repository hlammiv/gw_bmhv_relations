"""Track J4d: the renormalised one-loop chiral photon self-energy at d-dimensional momentum (own computation with
tl_lib.bubble_g) and the dressed-photon line options for gr_lib.build.

Pi^{ab}(k) (bar indices) = P1 kbar^a kbar^b + P2 gbar^{ab}, defined by: photon - iPi - photon =
(-i P/k^2)(i Pi)(-i P/k^2) = -i P Pi P/(k^2)^2, P = gbar - (1-xi) kbar kbar/k^2 (gr_lib conventions:
vertex i gbar, fermion i vslash_bar/v^2, loop factor i, closed right-handed loop -1/2 tr).
Pi_R = bare (exact in eps, carries EX = (-k^2)^{-eps}) - K (its MS pole at d-dim k) + Pi_fct,
Pi_fct = cg kbar^2 gbar, cg fixed by 4D transversality of Pi_R at O(eps^0) (zero-momentum placement, Paper I)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from tl_lib import *
from tl_lib import _sym
from gr_lib import form_eval

kq = qq; kh = Hqq            # bubble_g's external momentum q plays k here

def bare_pi():
    """returns (P1, P2) of the bare bubble as expressions in qq (= kbar^2), Hqq (= khat^2), EX."""
    # numerators: -(1/2) tr[gbar^a lslash gbar^b (l+k)slash] contracted with gbar_ab or kbar_a kbar_b
    sg, sk = form_eval(['g_(1,a1)*g_(1,l)*g_(1,a1)*(g_(1,l)+g_(1,k))',
                        'g_(1,k)*g_(1,l)*g_(1,k)*(g_(1,l)+g_(1,k))'], tag='pi')
    sub = {_sym('kk'): qq, _sym('kl'): qr, _sym('ll'): rr}
    res = []
    for s in (sg, sk):
        num = sp.expand(-sp.Rational(1, 2)*s.xreplace(sub))
        # int num/(r^2 (r+k)^2): lines r (1), r + q (1)
        b = bubble_g(num, 1, 0, 1, 0, 1, 0)
        tot = 0
        for e, v in b.items():
            tot += v*(-(qq + Hqq))**e
        res.append(sp.expand(tot))
    Sg, Sk = res
    P1 = sp.expand(sp.cancel((4*Sk - Sg*qq)/(3*qq**2)))
    P2 = sp.expand(sp.cancel((Sg - P1*qq)/4))
    # check polynomiality
    assert sp.denom(sp.together(P1)).free_symbols.isdisjoint({qq, Hqq}), P1
    return P1, P2

def renormalised():
    P1b, P2b = bare_pi()                     # carry the opaque normalisation symbol GN00
    K1, K2 = pole_part(subs_norm(P1b)), pole_part(subs_norm(P2b))
    # transversality at khat = 0, eps^0, EX -> 1
    t = subs_norm(sp.expand((P1b - K1)*qq**2 + (P2b - K2)*qq).xreplace({Hqq: 0}))
    t0 = sp.expand(t).coeff(eps, 0)
    cg = sp.factor(-t0/qq**2)
    P1 = sp.expand(P1b*EX - K1)
    P2 = sp.expand(P2b*EX - K2 + cg*qq)
    return dict(P1b=P1b, P2b=P2b, K1=K1, K2=K2, cg=cg, P1=P1, P2=P2)

def m3_formula():
    """calc/trackM3/dressed.py / fermion2.py closed form (coefficient of a TrY^2), for comparison."""
    I0 = mul(GNser(0, 0), lser(1/(eps*(1 - 2*eps))))*EX
    dd = 4 - 2*eps
    rb, rh = qq, Hqq
    P1 = -I0*lser(-(2 - dd)/(dd - 1)*(-1)) - sp.Rational(2, 3)/eps
    P2 = -I0*(lser(dd/2/(dd - 1))*rb + lser(1/(dd - 1))*rh) + (2*rb + rh)/(3*eps) + rb/3
    return sp.expand(P1), sp.expand(P2)

# ------------------------------------------------------------------ dressed photon options for build()
def _tmul(A, B, kb2):
    """(a1 g + b1 kk)(a2 g + b2 kk) with kk.kk = kb2 kk."""
    a1, b1 = A; a2, b2 = B
    return (sp.expand(a1*a2), sp.expand(a1*b2 + b1*a2 + b1*b2*kb2))

def dressed_options(m, P1, P2, ninsert=1):
    """gline options for a photon of graph momentum m dressed with ninsert insertions of Pi_R:
    -i P (Pi P)^ninsert / (k^2)^(1+ninsert).  P1, P2 given in qq, Hqq, EX; mapped to bar/hat squares of m."""
    U = sp.Symbol('U')
    kb2 = bdot(m, m); kh2 = hdot(m, m)
    sub = {qq: kb2, Hqq: kh2}
    Pi = (sp.expand(P2.xreplace(sub)), sp.expand(P1.xreplace(sub)))
    Pp = (sp.Integer(1), -gx*U)
    T = Pp
    for _ in range(ninsert):
        T = _tmul(T, Pi, kb2)
        T = _tmul(T, Pp, kb2)
    a, b = T
    opts = []
    for kind, co in (('metric', a), (('vector', m), b)):
        co = sp.expand(co)
        P = sp.Poly(co, U)
        for (u,), c in P.terms():
            opts.append((kind, -I, {normsign(m): 1 + ninsert + u}, sp.expand(c)))
    return opts

if __name__ == '__main__':
    R = renormalised()
    print('bare Pi (EX stripped):  P1 =', sp.collect(fin(subs_norm(R['P1b']), 1), eps, sp.factor))
    print('                        P2 =', sp.collect(fin(subs_norm(R['P2b']), 1), eps, sp.factor))
    print('MS pole K:  K1 =', R['K1'], '  K2 =', sp.factor(R['K2']))
    print('finite counterterm Pi_fct = cg kbar^2 gbar, cg =', R['cg'], '  [Paper I: -1/6 TrY^2 Abar dbar^2 Abar <-> 1/3]')
    m1, m2 = m3_formula()
    print('comparison with the calc/trackM3 closed form (through eps^2):',
          sp.simplify(fin(subs_norm(R['P1']) - m1, 2)), sp.simplify(fin(subs_norm(R['P2']) - m2, 2)))
