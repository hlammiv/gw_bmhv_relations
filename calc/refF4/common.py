"""refF4 common: 2D proper-time quadrature in (x,T), s = xT, t = (1-x)T, ds dt = T dT dx, p^2 = 1."""
import numpy as np
from scipy import integrate

def q2(f, eps=1e-11):
    """int_0^1 dx int_0^inf dT T f(x,T) with log-substituted T for accuracy."""
    def inner(x):
        g = lambda y: f(x, np.exp(y)) * np.exp(2 * y)  # T dT = T^2 dy
        v1, _ = integrate.quad(g, -40, 0, limit=400, epsabs=eps, epsrel=eps)
        v2, _ = integrate.quad(g, 0, 40, limit=800, epsabs=eps, epsrel=eps)
        return v1 + v2
    # x-integral, split near endpoints
    tot = 0.0
    for a, b in [(0, 1e-6), (1e-6, 1e-3), (1e-3, 0.5), (0.5, 1 - 1e-3), (1 - 1e-3, 1 - 1e-6), (1 - 1e-6, 1)]:
        v, _ = integrate.quad(inner, a, b, limit=200, epsabs=eps, epsrel=1e-10)
        tot += v
    return tot
