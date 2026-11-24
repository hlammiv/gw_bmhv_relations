"""Shared definitions for calc/trackG2 (J12: zero-in-a-neighbourhood Wilson terms).

Smooth step (Gevrey class 1+1/alpha):  S_alpha(t) = 0 (t<=0), 1 (t>=1),
    e^{-1/t^alpha} / (e^{-1/t^alpha} + e^{-1/(1-t)^alpha})  otherwise.
'Cut-out Wilson' function of the (covariant) Laplacian eigenvalue lam = phat^2 = sum_mu 4 sin^2(p_mu/2):
    f(lam) = (r/2) lam S((lam - lam0)/(lam1 - lam0)),
so W = f(-Delta[U]) is the ordinary Wilson term r sum(1-cos p) for lam >= lam1 and vanishes identically for lam <= lam0.
Doublers have lam = 4 n_pi >= 4 > lam1 for the parameters used, so they keep their ordinary Wilson mass 2 r n_pi.
"""
import numpy as np


def smooth_step(t, alpha=1.0):
    t = np.asarray(t, dtype=float)
    out = np.where(t >= 1, 1.0, 0.0)
    m = (t > 0) & (t < 1)
    tm = t[m]
    a = np.exp(-1.0 / tm ** alpha); b = np.exp(-1.0 / (1 - tm) ** alpha)
    out[m] = a / (a + b)
    return out


class CutWilson:
    def __init__(self, lam0=0.5, lam1=2.0, r=1.0, alpha=1.0):
        self.lam0, self.lam1, self.r, self.alpha = lam0, lam1, r, alpha

    def f(self, lam):
        lam = np.asarray(lam, dtype=float)
        return 0.5 * self.r * lam * smooth_step((lam - self.lam0) / (self.lam1 - self.lam0), self.alpha)

    def fp(self, lam, h=1e-5):
        return (self.f(lam + h) - self.f(lam - h)) / (2 * h)

    def dd1(self, a, b):
        """divided difference f[a,b]"""
        a = np.asarray(a, dtype=float); b = np.asarray(b, dtype=float) + 0 * a; a = a + 0 * b
        d = a - b; close = np.abs(d) < 1e-6
        out = np.empty_like(d)
        out[~close] = (self.f(a[~close]) - self.f(b[~close])) / d[~close]
        out[close] = self.fp(0.5 * (a[close] + b[close]))
        return out

    def dd2_aca(self, a, c):
        """f[a,c,a] = (f[a,c] - f'(a)) / (c - a)  (= f''(a)/2 for c -> a)"""
        a = np.asarray(a, dtype=float); c = np.asarray(c, dtype=float) + 0 * a; a = a + 0 * c
        d = c - a; close = np.abs(d) < 1e-4
        out = np.empty_like(d)
        out[~close] = (self.dd1(a[~close], c[~close]) - self.fp(a[~close])) / d[~close]
        h = 1e-3; ac = a[close]
        out[close] = (self.f(ac + h) + self.f(ac - h) - 2 * self.f(ac)) / (2 * h * h)
        return out


class LinearF(CutWilson):
    """f(lam) = (r/2) lam: the ordinary Wilson term (engine check)."""
    def __init__(self, r=1.0):
        super().__init__(r=r)

    def f(self, lam):
        return 0.5 * self.r * np.asarray(lam, dtype=float)


def chebyshev_coeffs(func, a, b, n):
    """coefficients c_m of func on [a,b] in T_m((2x-a-b)/(b-a)), m < n (Chebyshev-Gauss quadrature, 4n nodes)."""
    M = 4 * n
    th = (np.arange(M) + 0.5) * np.pi / M
    x = 0.5 * (a + b) + 0.5 * (b - a) * np.cos(th)
    fx = func(x)
    c = np.array([2.0 / M * np.sum(fx * np.cos(m * th)) for m in range(n)])
    c[0] /= 2
    return c


def laplacian_2d(U):
    """-Delta[U] (scalar) on an L x L torus, U[mu, x1, x2] on link (x, x+mu)."""
    L = U.shape[1]; V = L * L; idx = lambda a, b: (a % L) * L + (b % L)
    A = np.zeros((V, V), dtype=complex)
    for a in range(L):
        for b in range(L):
            i = idx(a, b); A[i, i] += 4
            for mu, (da, db) in enumerate(((1, 0), (0, 1))):
                j = idx(a + da, b + db); u = U[mu, a, b]
                A[i, j] -= u; A[j, i] -= np.conj(u)
    return A


def torus_l1(L):
    x = np.arange(L * L) // L; y = np.arange(L * L) % L
    dx = np.abs(x[:, None] - x[None, :]); dx = np.minimum(dx, L - dx)
    dy = np.abs(y[:, None] - y[None, :]); dy = np.minimum(dy, L - dy)
    return dx + dy
