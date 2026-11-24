"""Referee FF, script 2: per-level 4D loop with a SHARP cutoff |l|<L on the UNSHIFTED Euclidean loop momentum
(the least gauge-friendly 4D regulator), analytic in the level mass m.  Dirac fermion, vector coupling.
 Pi^{mu nu}(p) = int d^4l/(pi^2) tr[gamma^mu S(l) gamma^nu S(l+p)],  S = (-i lslash + m)/(l^2+m^2)   (overall factor dropped)
 Non-transversality measure:  p_mu p_nu Pi^{mu nu} = c0(L,m) p^2 + c2(L,m) p^4 + O(p^6).
   c0 = photon mass term (quadratic divergence), c2 = finite non-transverse p^2 g^{mu nu} term.
 Four-photon local term: coefficient c4(L,m) of (a^2)^2 in  int_{|l|<L} d^4l/(pi^2) ln((l+a)^2+m^2)  (constant field).
Outputs closed forms; they are used by r3_tower_sums.py.
"""
import sympy as sp
l, p, m, L, c, a, s = sp.symbols('l p m L c a s', positive=True)
# angular average in 4D over c = cos(theta): weight (2/pi) sin^2 theta dtheta  ->  int_{-1}^{1} (2/pi) sqrt(1-c^2) dc
def ang(expr): return sp.simplify(sp.integrate(sp.expand(expr) * 2/sp.pi * sp.sqrt(1 - c**2), (c, -1, 1)))
lp = l*p*c
kk = l**2 + 2*lp + p**2
N2 = -4*(2*lp*(lp + p**2) - p**2*(l**2 + lp)) + 4*m**2*p**2
integrand = N2 / ((l**2 + m**2) * (kk + m**2))
ser = sp.series(integrand, p, 0, 5).removeO()
res = {}
for order in (2, 4):
    co = ang(ser.coeff(p, order))
    # radial: d^4l/pi^2 = 2 l^3 dl * (angular average)
    val = sp.simplify(sp.integrate(sp.simplify(co * 2 * l**3), (l, 0, L)))
    res[order] = sp.factor(sp.simplify(val))
print("c0(L,m) =", res[2])
print("c2(L,m) =", res[4])
print("  c0 large-L:", sp.series(res[2].subs(L, 1/s), s, 0, 1), "   c0 at m=0:", sp.limit(res[2], m, 0))
print("  c2 limits: L->oo at fixed m:", sp.limit(res[4], L, sp.oo), ";  m->0 at fixed L:", sp.limit(res[4], m, 0), ";  m->oo:", sp.limit(res[4], m, sp.oo))
# four-photon
la = l*a*c
V = sp.series(sp.log(l**2 + 2*la + a**2 + m**2), a, 0, 5).removeO()
out = {}
for order in (2, 4):
    co = ang(V.coeff(a, order))
    out[order] = sp.factor(sp.simplify(sp.integrate(sp.simplify(co * 2 * l**3), (l, 0, L))))
print("b2(L,m) [a^2 term] =", out[2])
print("c4(L,m) [a^4 term] =", out[4])
print("  c4 limits: L->oo:", sp.limit(out[4], L, sp.oo), "; m->0:", sp.limit(out[4], m, 0), "; m->oo:", sp.limit(out[4], m, sp.oo))
x = sp.symbols('x', positive=True)   # x = m^2/L^2
print("as functions of x=m^2/L^2:  c0/L^2 =", sp.simplify(res[2].subs(m, sp.sqrt(x)*L)/L**2), "; c2 =", sp.simplify(res[4].subs(m, sp.sqrt(x)*L)),
      "; b2/L^2 =", sp.simplify(out[2].subs(m, sp.sqrt(x)*L)/L**2), "; c4 =", sp.simplify(out[4].subs(m, sp.sqrt(x)*L)))
