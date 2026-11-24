"""
Master integral M(e) = F(1,1,1,1; 1+e) (kite with rung index 1+e, d = 4-2e) from Kotikov's
one-fold series (Kotikov PLB 375 (1996) 240; quoted as Eq. res:I(al):Kotikov in Kotikov-Teber,
arXiv:1805.05109):
  G(2L+2;1,1,1,1,a) = -2 Gam(L)Gam(L-a)Gam(1-2L+a) [ Gam(L)/(Gam(2L)Gam(3L-a-1)) S + pi cot(pi(2L-a))/Gam(2L) ],
  S = sum_n Gam(n+2L)/(Gam(n+1+a)(n+1-L+a)),   L = d/2-1.
Normalisation: engine convention (measure e^{e gamma} d^dl/(i pi^{d/2}) per loop, -k^2 = 1, gamma_E
dropped) = Kotikov G * e^{2 e gamma}; fixed and tested against engine.F2 at a = 1, 2, 3 (master_test).
Laurent coefficients in e by a Cauchy integral on a circle (trapezoidal rule, exponentially accurate).
"""
import mpmath as mp


def kotikov(eps, a):
    L = 1 - eps
    S = mp.nsum(lambda n: mp.gamma(n + 2*L)/(mp.gamma(n + 1 + a)*(n + 1 - L + a)), [0, mp.inf],
                method='levin')
    br = mp.gamma(L)/(mp.gamma(2*L)*mp.gamma(3*L - a - 1))*S + mp.pi*mp.cot(mp.pi*(2*L - a))/mp.gamma(2*L)
    return -2*mp.gamma(L)*mp.gamma(L - a)*mp.gamma(1 - 2*L + a)*br


def kite_msbar(eps, a):
    return kotikov(eps, a)*mp.exp(2*eps*mp.euler)


def taylor_coeffs(f, nmax, r=mp.mpf('0.12'), N=64):
    """Taylor coefficients c_0..c_nmax of an analytic f around 0 (no pole)."""
    pts = [r*mp.expjpi(2*mp.mpf(j)/N) for j in range(N)]
    vals = [f(z) for z in pts]
    out = []
    for n in range(nmax + 1):
        s = mp.fsum(vals[j]*pts[j]**(-n) for j in range(N))/N
        out.append(s)
    return out
