"""Track L7: independent analytic check of the O(eta) machinery at one loop.  BMHV one-loop fermion self-energy
Sigma = pbar-slash f, f = f0 + eta f1.  The Feynman-gauge part is gammabar^mu qbar-slash gammabar_mu = -2 qbar-slash
with int q^rho/(k^2 q^2) ~ p^rho: no eta dependence.  The (1-xi) part, projected with tr[pbar-slash .]/4:
  2(kbar.pbar)^2 - kbar^2 (kbar.pbar) - kbar^2 pbar^2 ,  tensor reduction of int k^a k^b (k^a k^b k^c) /(k^4 (p-k)^2)
  = A2 g + B2 pp  (A3 (gp)_sym + B3 ppp), projected on the barred subspace (gbar.g = 4, p.pbar = pbar^2 = 1-eta):
  f(1-eta) = (1-eta)[-2A2 - 6A3 + (B2 - B3)(1-eta)],  so  f1/f0|_(xi part) = -(B2-B3)/(-2A2-6A3+B2-B3).
Compared with res_S1BP.pkl (run.py S 1 B P): one-loop S1 / (S0(xi) - S0(xi=1))."""
import os, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep = sp.symbols('ep'); d = 4 - 2 * ep


def G(a, b):
    if a <= 0 or b <= 0:
        return 0
    return sp.gamma(d / 2 - a) * sp.gamma(d / 2 - b) * sp.gamma(a + b - d / 2) / (sp.gamma(a) * sp.gamma(b) * sp.gamma(d - a - b))


def I(n, a, b):
    """int (k.p)^n / (k^2a (p-k)^2b), p^2 = 1, k.p = (k^2 + 1 - (p-k)^2)/2"""
    x, y = sp.symbols('x y')
    if n == 0:
        return G(a, b)
    return sum(c * G(a - i, b - j) for (i, j), c in sp.Poly(sp.expand(((x + 1 - y) / 2) ** n), x, y).terms())


A2, B2, A3, B3 = sp.symbols('A2 B2 A3 B3')
s2 = sp.solve([d * A2 + B2 - G(1, 1), A2 + B2 - I(2, 2, 1)], [A2, B2])
s3 = sp.solve([(d + 2) * A3 + B3 - I(1, 1, 1), 3 * A3 + B3 - I(3, 2, 1)], [A3, B3])
ratio = sp.simplify(-(s2[B2] - s3[B3]) / (-2 * s2[A2] - 6 * s3[A3] + s2[B2] - s3[B3]))
rser = sp.series(ratio, ep, 0, 3).removeO()
print('analytic f1/f0 (xi part) =', rser)
r = pickle.load(open(os.path.join(HERE, 'res_S1BP.pkl'), 'rb'))['one']
xi, C2 = sp.symbols('xi C2')
S0 = sp.expand(r['S0']).coeff(C2, 1); S1 = sp.expand(r['S1']).coeff(C2, 1)
num = sp.expand(S0 - S0.subs(xi, 1))
pred = sp.expand(sp.series(sp.expand(num * rser), ep, 0, 2).removeO())
diff = sp.expand(pred - S1)
print('code one-loop S1 =', sp.factor(S1), '; predicted =', sp.factor(pred))
print('summary:', 'PASS' if diff == 0 else 'FAIL')
