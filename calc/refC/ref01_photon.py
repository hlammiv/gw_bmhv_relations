"""Referee check 1: one-loop photon two-point function, standard BMHV (B) and 'vector-like, one projector' (V).
Fully analytic route, independent of the author's matrix engine:
  i Pi^{mu nu} = - e^2 Y^2 int tr[G^mu S(k) G^nu S(k+p)]/(k^2 (k+p)^2)   (mu,nu four-dimensional)
  B:  tr[gb^mu P_R k gb^nu P_R q] -> gamma5-even part = 2 (kb^mu qb^nu + kb^nu qb^mu - gb^{mu nu} kb.qb)
  V:  tr[gb^mu P_R k gb^nu q]     -> gamma5-even part = 2 (kb^mu qb^nu + kb^nu qb^mu - gb^{mu nu} k.q)
(the two traces are also verified here with explicit matrices), gamma5-odd parts ~ eps^{mu nu k q} integrate to 0.
Tensor integrals with the d-dimensional formulae; Feynman parameter integral done exactly via Beta functions.
External p has a hat part (phat2).  Units i/(16 pi^2) (4pi)^eps.
"""
import sympy as sp
from ref_engine import *

# ---- trace identities with explicit matrices
k = list(sp.symbols('k0:6')); q = list(sp.symbols('q0:6'))
gb = lambda m,n: ETA[m] if m==n else 0
for m in range(4):
    for n in range(4):
        tB = tr(G[m]*PR*sl(k)*G[n]*PR*sl(q)); tV = tr(G[m]*PR*sl(k)*G[n]*sl(q))
        evB = 2*(k[m]*q[n]+k[n]*q[m]-gb(m,n)*dot(bar(k),bar(q)))
        evV = 2*(k[m]*q[n]+k[n]*q[m]-gb(m,n)*dot(k,q))
        # gamma5-odd remainder must be antisymmetric in (m,n) and the same in B and V
        oddB = sp.expand(tB-evB); oddV = sp.expand(tV-evV)
        assert sp.expand(oddB-oddV)==0
        assert sp.expand(oddB + (tr(G[n]*PR*sl(k)*G[m]*PR*sl(q))-2*(k[m]*q[n]+k[n]*q[m]-gb(m,n)*dot(bar(k),bar(q)))))==0
print("trace identities (even parts, common antisymmetric gamma5-odd part) verified with explicit matrices")

# ---- analytic integration. k = l - x p, q = l + (1-x) p, Delta = -x(1-x) p^2
x = sp.Symbol('x', positive=True)
pb2, ph2, Lg = sp.symbols('pbar2 phat2 L')      # pbar^2, phat^2 (phat2<0 physically), L = log(-p^2/mu^2)
p2 = pb2+ph2
# coefficient functions:  i Pi^{mu nu}/(e^2 Y^2) = A * pb^mu pb^nu + Bc * gb^{mu nu}
def beta_int(expr, power):
    """int_0^1 dx  poly(x) * (x(1-x))^power  exactly"""
    P = sp.Poly(sp.expand(expr), x); r = 0
    for (n,), c in P.terms():
        r += c*sp.gamma(n+1+power)*sp.gamma(1+power)/sp.gamma(n+2+2*power)
    return r
d = 4-2*eps
def I0(m, power_of_Delta_shift=0):   # int 1/(l^2-D)^2 : (-1)^2 Gamma(eps) D^-eps
    pass
# scalar integrals for m=2 in units i/16pi^2 (4pi)^eps, with D = x(1-x) * (-p2):
#   int 1/(l^2-D)^2     = Gamma(eps) D^-eps
#   int l^2/(l^2-D)^2   = -(d/2) Gamma(eps-1) D^(1-eps)
#   lbar^mu lbar^nu -> gb^{mu nu} l^2/d ; lbar^2 -> (4/d) l^2 ; lhat^2 -> ((d-4)/d) l^2 ; l^2 -> l^2
J0 = lambda poly: sp.gamma(eps)*(-p2)**(-eps)*beta_int(poly, -eps)
J2 = lambda poly: -(d/2)*sp.gamma(eps-1)*(-p2)**(1-eps)*beta_int(poly, 1-eps)
def Pi(scheme):
    # numerator -2*(kb^mu qb^nu + kb^nu qb^mu - gb (k.q)_scheme), k.q_B = kb.qb, k.q_V = kb.qb + kh.qh
    # pb^mu pb^nu coefficient:  -2 * 2 * (-x(1-x))
    A = J0(4*x*(1-x))
    # gb coefficient: from l l: -2*(2/d - c)*l^2 with c = 4/d (B) or 1 (V);  from p: +2*(-x(1-x)) * (pb2 [+ph2])
    c = 4/d if scheme=='B' else 1
    pp = pb2 if scheme=='B' else p2
    Bc = J2(-2*(2/d-c)) + J0(-2*x*(1-x)*pp)
    return A, Bc
out = {}
for s in ('B','V'):
    A, Bc = Pi(s)
    ser = lambda e: sp.expand(sp.series(e.subs((-p2)**(-eps), sp.exp(-eps*Lg)).subs((-p2)**(1-eps), -p2*sp.exp(-eps*Lg)), eps, 0, 1).removeO())
    # remove Euler gamma (units of Gamma(1+eps)): multiply by exp(eps*EulerGamma)
    A = ser(A*sp.exp(eps*sp.EulerGamma)); Bc = ser(Bc*sp.exp(eps*sp.EulerGamma))
    out[s] = (sp.expand(A), sp.expand(Bc))
    print(f"\nscheme {s}:  i Pi^(mu nu)/(e^2 Y^2) = A pb^mu pb^nu + B gb^(mu nu),  units i/16pi^2")
    print("   A =", sp.collect(out[s][0], eps)); print("   B =", sp.collect(sp.expand(out[s][1]), [eps, Lg]))
AB, BB = out['B']; AV, BV = out['V']
G_B = sp.expand(BB+AB*pb2)   # coefficient of gb in the basis {pb pb - pbar^2 gb, gb}
# V transverse w.r.t. the full d-dim momentum for 4-dim indices:  pb_mu Pi^{mu nu} = (A pb2 + B) pb^nu;  transversality in d dims
# of the full tensor A(p^mu p^nu - p^2 g) restricted to barred indices means  B = -A p^2
print("\nV transverse (B_V + A_V p^2 == 0):", sp.simplify(BV + AV*p2) == 0)
nonT = sp.expand(BB + AB*p2)     # non-transverse part of B: coefficient of gb^{mu nu} beyond A(pb pb - p^2 gb)
print("B: non-transverse remainder  i Pi_B - A (pb pb - p^2 gb) =", sp.collect(nonT, eps), " * gb^(mu nu)")
print("   in the basis of 2109.11042 [ (pb pb - pbar^2 gb) and gb ]: pole of gb-term:", G_B.coeff(eps,-1),
      "; finite at phat=0:", G_B.coeff(eps,0).subs(ph2,0))
print("B: pole of A:", AB.coeff(eps,-1), " finite A:", AB.coeff(eps,0))
diff = sp.expand(BV-BB)
print("i(Pi_V - Pi_B)/(e^2Y^2) = [", sp.collect(diff, eps), "] gb^(mu nu)   (A_V - A_B =", sp.simplify(AV-AB), ")")
assert sp.simplify(BV+AV*p2)==0
assert sp.expand(diff.coeff(eps,-1) + ph2/3)==0 and sp.expand(diff.coeff(eps,0).subs(ph2,0) - pb2/3)==0
assert sp.expand(G_B.coeff(eps,-1) + ph2/3)==0 and sp.expand(G_B.coeff(eps,0).subs(ph2,0) + pb2/3)==0
assert AB.coeff(eps,-1)==sp.Rational(2,3)
print("\nRESULT: pole_B = (2/3)(pb pb - pbar^2 gb) - (1/3) phat^2 gb ; finite non-transverse_B = -(1/3) pbar^2 gb ;")
print("        LIM(Pi_V - Pi_B) = +(1/3) pbar^2 gb, pole -(1/3) phat^2 gb.")
