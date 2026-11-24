"""(a2) core-coupled photon: Ward violation L1 - A at general xi.
Reference split h -> c1 T^(-n/2), H2 -> c2 T^(1-n) (exact small-T forms); with these the integrals are Gamma functions;
the remainder vanishes identically at n = 0 and converges, so it is O(n).  Hence the O(n^0) part is analytic.
Numerical check of the full integral at n = -0.3, -0.2 (omega = 1, 4)."""
import sympy as sp, numpy as np, pickle, mpmath as mp
from scipy import integrate, interpolate
x, S, n, rho, w = sp.symbols('x S n rho omega', real=True)
X = {k: sp.sympify(v, locals={'x': x, 'S': S}) for k, v in pickle.load(open('r3_sym.pkl', 'rb')).items()}
c1 = (4 * w)**(-n / 2); c2 = (4 * w)**(-n) * sp.gamma(1 - n / 2)**2 / sp.gamma(2 - n)
def terms(poly, coeff, alpha, rpow, xpow):
    """poly(x,S) * coeff * T^alpha * rho^rpow * x^xpow, T=(1-x)rho, S=1/(2rho) -> list of (coef, a, b, c) for rho^a x^b (1-x)^c"""
    out = []
    P = sp.Poly(sp.expand(poly), x, S)
    for (ex, eS), cf in P.terms():
        out.append((cf * coeff * sp.Rational(1, 2)**eS, rpow + alpha - eS, xpow + ex, alpha))
    return out
dl = sp.symbols('delta')
def integ(tl):
    """int_0^1 dx int_0^inf rho drho rho^a x^b (1-x)^(c+delta) exp(-x(1-x) rho); delta -> 0 at the end
    (individual terms have x->1 (IR) endpoint singularities that cancel in the sum)"""
    tot = 0
    for cf, a, b, c in tl:
        a1 = a + 1; c = c + dl
        tot += cf * sp.gamma(a1 + 1) * sp.gamma(b - a1) * sp.gamma(c - a1) / sp.gamma(b + c - 2 * a1)
    return tot
feyn = (terms(X[('F', 'qgq')], c2, 1 - n, -2, 0) + terms(X[('F', 'g')], c1, -n / 2, -2, 0)
        + terms(-X[('F', 'qq')], c1, 1 - n / 2, -2, 0))
gauge = (terms(-X[('X', 'qgq')], c2, 1 - n, -1, 1) + terms(-X[('X', 'g')], c1, -n / 2, -1, 1)
         + terms(X[('X', 'qq')], c1, 1 - n / 2, -1, 1))
LF = integ(feyn); LX = integ(gauge)
mp.mp.dps = 40
_fF = sp.lambdify((n, w, dl), LF, 'mpmath'); _fX = sp.lambdify((n, w, dl), LX, 'mpmath')
def fF0(z, ww): return (_fF(z, ww, mp.mpf('1e-15')) + _fF(z, ww, mp.mpf('-1e-15'))) / 2
def fX0(z, ww): return (_fX(z, ww, mp.mpf('1e-15')) + _fX(z, ww, mp.mpf('-1e-15'))) / 2
for ww in [1, 4]:
    for nn in ['1e-8', '-1e-8', '-0.3']:
        z = mp.mpf(nn)
        print('omega=%d n=%s: n*(L1-A)_F=%.8f  (L1-A)_F-1/n=%.8f |  n*(L1-A)_xi/(1-xi)=%.8f  (L1-A)_xi/(1-xi)+1/n=%.8f'
              % (ww, nn, float(z * fF0(z, ww)), float(fF0(z, ww) - 1 / z), float(z * fX0(z, ww)), float(fX0(z, ww) + 1 / z)))
fF = fF0; fX = fX0

# full numerical integral at n<0, independent quadrature (log rho), H2 tabulated
def full(nn, ww, remainder=True):
    h0 = lambda t: (-np.expm1(-4 * ww * t))**(-nn / 2)
    c1n = (4 * ww)**(-nn / 2); c2n = (4 * ww)**(-nn) * float(mp.gamma(1 - nn / 2)**2 / mp.gamma(2 - nn))
    h = h0
    lT = np.linspace(-60, 12, 1200)
    H2 = []
    for L_ in lT:
        TT = np.exp(L_)
        v, _ = integrate.quad(lambda z: h(TT * z) * h(TT * (1 - z)), 0, 1, limit=200, epsabs=0, epsrel=1e-12)
        H2.append(TT * v)
    sp_H2 = interpolate.CubicSpline(lT, np.log(H2))
    H2f0 = lambda t: np.exp(sp_H2(np.log(t)))
    if remainder:
        h = lambda t: h0(t) - c1n * t**(-nn / 2)
        H2f = lambda t: H2f0(t) - c2n * t**(1 - nn)
    else:
        H2f = H2f0
    fx = {k: sp.lambdify((x, S), v, 'numpy') for k, v in X.items()}
    def integrand(xx, lr, part):
        r = np.exp(lr); Tt = (1 - xx) * r; Sv = 1 / (2 * r); E = np.exp(-xx * (1 - xx) * r)
        if Tt < np.exp(-59): return 0.0
        if part == 'F':
            val = r**-2 * (fx[('F', 'qgq')](xx, Sv) * H2f(Tt) + fx[('F', 'g')](xx, Sv) * h(Tt) - fx[('F', 'qq')](xx, Sv) * Tt * h(Tt))
        else:
            val = -r**-2 * xx * r * (fx[('X', 'qgq')](xx, Sv) * H2f(Tt) + fx[('X', 'g')](xx, Sv) * h(Tt) - fx[('X', 'qq')](xx, Sv) * Tt * h(Tt))
        return val * E * r * r  # rho drho = rho^2 dlog rho
    out = []
    for part in 'FX':
        v = 0
        for xa, xb in [(0, 0.02), (0.02, 0.5), (0.5, 0.98), (0.98, 1)]:
            vv, _ = integrate.nquad(lambda lr, xx: integrand(xx, lr, part), [[-55, 11], [xa, xb]], opts=[{'limit': 300, 'epsrel': 1e-9}, {'limit': 100, 'epsrel': 1e-9}])
            v += vv
        out.append(v)
    return out
print('remainder = full - reference (must vanish linearly as n -> 0):')
for ww in [1.0, 4.0]:
    for nn in [-0.3, -0.2, -0.1, -0.05, 0.05, 0.1]:
        rF, rX = full(nn, ww)
        print('omega=%.0f n=%+.2f  rem_F=%+.6f rem_F/n=%+.4f   rem_X=%+.6f rem_X/n=%+.4f' % (ww, nn, rF, rF / nn, rX, rX / nn))
    aF, aX = full(-0.3, ww, remainder=False)
    print('   consistency n=-0.3: full F=%.6f vs ref+rem; full X=%.6f' % (aF, aX))
