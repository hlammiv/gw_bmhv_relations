"""SC2 / C8 (a2): core-coupled 4D photon, Ward violation L1 - A at general xi.
Claim (trackF_fermion.tex Sec. 4 (a2), from referee refF4/r3 only):  L1 - A = xi/n + (3 - xi)/2 + O(n).

Set-up (trackF_fermion.tex Sec. 3(a2), 4): internal line S(q) = -i qslash g(q^2),
   g(Q) = (1/4w) B(Q/4w, 1 - n/2) = int dt e^{-tQ} (1-e^{-4wt})^{-n/2},
4D photon D_{nu rho}(k) = [delta - (1-xi) k k / k^2]/k^2, strictly 4D loop.  In units i e^2 (4 pi)^-2,
   L1 - A = gamma^mu coefficient of  int d^4k/pi^2 D_{nu rho}(k) gamma^nu [qslash g^mu qslash g^2 + gamma^mu g + 2 q^mu qslash g'] gamma^rho,
q = p - k (this is Lambda + dSigma/dp; it vanishes identically for g = 1/Q).

Method (different from refF4/r3, which worked in proper time with Feynman parameters):
 (1) momentum space; explicit-matrix Dirac traces; projection on gamma^mu, p^mu pslash; scalar products rewritten in
     K = k^2, Q = q^2, P = p^2; every term is a massless one-loop integral with non-integer powers,
       int d^4k/pi^2 K^-a Q^-b = P^{2-a-b} G(a,b),  G = Gamma(a+b-2)Gamma(2-a)Gamma(2-b)/(Gamma(a)Gamma(b)Gamma(4-a-b)),
     after replacing g by its large-Q form g_as = C Q^{-1+delta}, C = Gamma(1-delta)(4w)^{-delta}, delta = n/2 (exact in n).
 (2) the remainder (g - g_as) is UV convergent and vanishes identically at n = 0 (g = g_as = 1/Q there), hence is O(n);
     checked numerically with the exact Beta-function g at w = p^2 = 1 for n = -0.2, -0.1 by direct 2D momentum quadrature.
"""
import sympy as sp, mpmath as mp, sys

I = sp.I
s = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
Z2 = sp.zeros(2); E2 = sp.eye(2)
def blk(a, b, c, d): return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))
G = [blk(Z2, -I * s[k], I * s[k], Z2) for k in range(3)] + [blk(Z2, E2, E2, Z2)]
k0, k3, pp = sp.symbols('k0 k3 pp', real=True)        # p = (0,0,0,pp), k = (k0,0,0,k3)
pv = [0, 0, 0, pp]; kv = [k0, 0, 0, k3]; qv = [pv[i] - kv[i] for i in range(4)]
def sl(v): return sum((G[i] * v[i] for i in range(4)), sp.zeros(4))
P_, K_, Q_ = sp.symbols('P K Q', positive=True)
gs, g2s, gps = sp.symbols('g g2 gp')       # placeholders for g, g^2, g'
xi = sp.symbols('xi')
ks, qs, ps = sl(kv), sl(qv), sl(pv)
def bracket(mu):
    return qs * G[mu] * qs * g2s + G[mu] * gs + 2 * qv[mu] * qs * gps
# Feynman part: gamma^nu B gamma_nu / K ; gauge part: -(1-xi) kslash B kslash / K^2
def proj(Mfun):
    T1 = sp.expand(sum((G[m] * Mfun(m)).trace() for m in range(4)) / 4)
    T2 = sp.expand(sum((ps * pv[m] * Mfun(m)).trace() for m in range(4)) / 4)
    return sp.expand((T1 - T2 / P_) / 3)    # gamma^mu coefficient X1 (P = pp^2)
XF = proj(lambda m: sum((G[nu] * bracket(m) * G[nu] for nu in range(4)), sp.zeros(4)))
XG = proj(lambda m: ks * bracket(m) * ks)
# rewrite in invariants: k0^2 = K - k3^2, k3 = (K + P - Q)/(2 pp)
def inv(e):
    e = sp.expand(e.subs(pp**2, P_))
    e = sp.expand(e.subs(k0**2, K_ - k3**2))
    e = sp.expand(e.subs(k3, (K_ + P_ - Q_) / (2 * sp.sqrt(P_))).subs(pp, sp.sqrt(P_)))
    assert not e.has(k0) and not e.has(pp)
    return sp.expand(e)
XF, XG = inv(XF), inv(XG)
print("Feynman integrand (x 1/K):", sp.factor(XF))
print("gauge integrand (x 1/K^2):", sp.factor(XG))

d = sp.symbols('delta')
eta = sp.symbols('eta')
C = sp.symbols('C', positive=True)
def Gf(a, b): return sp.gamma(a + b - 2) * sp.gamma(2 - a) * sp.gamma(2 - b) / (sp.gamma(a) * sp.gamma(b) * sp.gamma(4 - a - b))
def integrate_terms(expr, Kpow):
    """expr polynomial in K,Q,P and g,g2,gp; times K^Kpow; g -> C Q^(-1+d), g2 -> C^2 Q^(-2+2d), gp -> C(-1+d) Q^(-2+d)"""
    tot = 0
    for gsym, cf, qpow in ((gs, C, -1 + d), (g2s, C**2, -2 + 2 * d), (gps, C * (-1 + d), -2 + d)):
        part = sp.expand(expr.coeff(gsym))
        poly = sp.Poly(part, K_, Q_)
        for (eK, eQ), c in poly.terms():
            a = -(eK + Kpow) + eta; b = -(eQ + qpow)   # eta: auxiliary analytic IR regulator on the photon line
            tot += c * cf * P_**(2 - a - b) * Gf(a, b)
    return tot
LF = integrate_terms(XF, -1)
LG = integrate_terms(XG, -2)
tot = LF - (1 - xi) * LG
Cv = sp.gamma(1 - d) * (4 * sp.symbols('omega', positive=True))**(-d)
nn = sp.symbols('n')
OM = sp.symbols('omega', positive=True)
def laurent(e, name):
    """numerical Laurent expansion in n at high precision: IR regulator eta -> 1e-40 (IR poles cancel in the sum),
    then c_{-1}, c_0 from a polynomial fit of n*f(n) at small n; done for two values of omega."""
    f = sp.lambdify((eta, nn, OM), e.subs(C, Cv.subs(sp.Symbol('omega', positive=True), OM)).subs(P_, 1).subs(d, nn / 2), 'mpmath')
    mp.mp.dps = 80
    out = []
    for om in (mp.mpf(1), mp.mpf(4)):
        e1, e2 = mp.mpf('1e-40'), mp.mpf('2e-40')
        hs = [mp.mpf(-k) / 1000 for k in range(1, 9)]
        vals = [h * f(e1, h, om) for h in hs]
        vals2 = [h * f(e2, h, om) for h in hs]
        irdep = max(abs(a - b) for a, b in zip(vals, vals2))
        cf = mp.polyfit(hs, vals, 7) if hasattr(mp, 'polyfit') else None
        # Lagrange extrapolation to h = 0 of n f(n) and of its derivative
        def lag(xs, ys, x0, der=False):
            tot = 0
            for i, xi_ in enumerate(xs):
                if not der:
                    li = mp.mpf(1)
                    for j, xj in enumerate(xs):
                        if j != i: li *= (x0 - xj) / (xi_ - xj)
                else:
                    li = 0
                    for m_ in range(len(xs)):
                        if m_ == i: continue
                        t = 1 / (xi_ - xs[m_])
                        for j, xj in enumerate(xs):
                            if j != i and j != m_: t *= (x0 - xj) / (xi_ - xj)
                        li += t
                tot += ys[i] * li
            return tot
        res, const = lag(hs, vals, 0), lag(hs, vals, 0, der=True)
        print(f"   {name}, omega/p^2={mp.nstr(om,2)}: residue {mp.nstr(res, 15)}, constant {mp.nstr(const, 15)}   (IR-regulator dependence {mp.nstr(irdep, 3)})")
        out.append((res, const, irdep))
    return out
rF = laurent(LF, 'Feynman'); rG = laurent(LG, 'gauge per -(1-xi)')
print("\nexact (Gamma functions, xi-dependence assembled):")
okn = True
for (aF, bF, eF), (aG, bG, eG) in zip(rF, rG):
    okn &= abs(aF - 1) < 1e-12 and abs(bF - 1) < 1e-12 and abs(aG - 1) < 1e-12 and abs(bG + mp.mpf(1) / 2) < 1e-12 and eF < 1e-30 and eG < 1e-30
print("   Feynman: 1/n + 1;   gauge part L_G = 1/n - 1/2 so that  -(1-xi) L_G = (1-xi)(-1/n + 1/2)")
print("   total  L1 - A = [1/n + 1] + (1-xi)[-1/n + 1/2] = xi/n + (3-xi)/2   (omega-independent)")
ok = okn
print("   all numbers as stated (to 1e-12; Lagrange extrapolation error):", ok)

# ---- (2) numerical check of the remainder with the exact g at w = 1, P = 1 ----
import numpy as np
from scipy import integrate, special
fF = sp.lambdify((K_, Q_, gs, g2s, gps), XF.subs(P_, 1) / K_, 'numpy')
fG = sp.lambdify((K_, Q_, gs, g2s, gps), XG.subs(P_, 1) / K_**2, 'numpy')
def gex(Q, n, w=1.0):
    z = Q / (4 * w); b = 1 - n / 2
    B = np.exp(special.gammaln(z) + special.gammaln(b) - special.gammaln(z + b)) / (4 * w)
    return B, B * (special.digamma(z) - special.digamma(z + b)) / (4 * w)
def gas(Q, n, w=1.0):
    dd = n / 2; Cc = special.gamma(1 - dd) * (4 * w)**(-dd)
    return Cc * Q**(-1 + dd), Cc * (-1 + dd) * Q**(-2 + dd)
def remainder(n, f, ny=40, nt=64):
    """fixed tensor Gauss-Legendre grid in (y = ln k^2, theta), panels refined around y = 0 (q -> 0 at theta = 0),
    theta = pi u^2 grading near theta = 0.  (nquad was far too slow.)"""
    from numpy.polynomial.legendre import leggauss
    xg, wg = leggauss(ny); xt, wt = leggauss(nt)
    edges = np.concatenate([np.linspace(-14, -3, 6), np.linspace(-3, -0.05, 12)[1:], [-0.01, 0.01],
                            np.linspace(0.05, 3, 12), np.linspace(3, 30, 10)[1:]])   # wider ranges lose digits (cancellations)
    uu = 0.5 * (xt + 1); th = np.pi * uu**2; wth = 0.5 * wt * 2 * np.pi * uu
    tot = 0.0
    for a_, b_ in zip(edges[:-1], edges[1:]):
        y = a_ + 0.5 * (b_ - a_) * (xg + 1); wy = 0.5 * (b_ - a_) * wg
        Y, TH = np.meshgrid(y, th, indexing='ij'); W = np.outer(wy, wth)
        K = np.exp(Y); Q = K + 1 - 2 * np.sqrt(K) * np.cos(TH)
        g1, d1 = gex(Q, n); g0, d0 = gas(Q, n)
        tot += np.sum(W * K * K * 2 / np.pi * np.sin(TH)**2 * (f(K, Q, g1, g1**2, d1) - f(K, Q, g0, g0**2, d0)))
    return tot
print("\nremainder (exact g - large-Q form), w = p^2 = 1; must be O(n):")
rem = {}
for n in (-0.2, -0.1, -0.05):
    rf = remainder(n, fF); rg = remainder(n, fG); rem[n] = (rf, rg)
    print(f"      (finer grid: rem_F = {remainder(n, fF, 56, 96):+.7f})")
    print(f"   n={n:+.2f}: rem_F = {rf:+.7f} (rem_F/n = {rf/n:+.5f}),  rem_G = {rg:+.7f} (rem_G/n = {rg/n:+.5f})")
ok &= abs(rem[-0.05][0]) < abs(rem[-0.1][0]) < abs(rem[-0.2][0]) and abs(rem[-0.05][1]) < abs(rem[-0.1][1]) < abs(rem[-0.2][1])
print("   [refF4/r3 (proper time), w=1: rem_F/n = +3.43, +3.09, +2.95;  rem_X/n = -1.22, -1.09, -1.05 at n = -0.2, -0.1, -0.05]")
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)
