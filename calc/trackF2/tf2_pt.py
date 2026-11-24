"""Shared numerical helpers for the integrated one-loop quantities (Track F2).

2D proper-time integrals over (x, T), s = x T (photon), t = (1-x) T (fermion), measure ds dt = T dT dx.
inner: T = exp(v); quad in v; outer: quad in x with breakpoints near the endpoints.
"""
import numpy as np
from scipy.integrate import quad


def tau(t, w):
    """(1 - e^{-2wt})/(2w), stable for small w t"""
    return t if w * t < 1e-12 else -np.expm1(-2 * w * t) / (2 * w)


def int_xT(f, p2=1.0, eps=1e-11, vmin=-45.0, xbreaks=(1e-6, 1e-3, 0.05, 0.5, 0.95, 1 - 1e-3, 1 - 1e-6)):
    """int_0^1 dx int_0^inf dT f(x, T)  (f includes everything, also the Jacobian T of ds dt).
    T < e^vmin is dropped: for an integrand ~ T^(-1+c) this costs e^(c vmin)/c, so unsubtracted integrals with
    small |n| need vmin ~ -60/|n| (callers pass it); subtracted (O(T)) integrands are fine with the default."""
    def inner(x):
        a = max(x * (1 - x) * p2, 1e-300)
        vmax = np.log(80.0 / a)
        g = lambda v: f(x, np.exp(v)) * np.exp(v)
        npc = max(8, int((vmax - vmin) / 6))
        pts = np.linspace(vmin, vmax, npc + 1)
        return sum(quad(g, pts[i], pts[i + 1], epsabs=eps, epsrel=1e-10, limit=200)[0] for i in range(npc))
    edges = (0.0,) + tuple(xbreaks) + (1.0,)
    return sum(quad(inner, edges[i], edges[i + 1], epsabs=eps, epsrel=1e-10, limit=200)[0] for i in range(len(edges) - 1))


def gl_nodes(N=400):
    """Gauss-Legendre on (0,1) after x = (1 - cos(pi y))/2, which clusters nodes at both ends."""
    y, wy = np.polynomial.legendre.leggauss(N)
    y = (y + 1) / 2; wy = wy / 2
    x = (1 - np.cos(np.pi * y)) / 2
    wx = wy * np.pi * np.sin(np.pi * y) / 2
    return x, wx
