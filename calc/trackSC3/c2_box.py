"""SC3 item (4): C2, theory A.  Momentum-dependent one-loop four-photon function of a Dirac fermion of mass m >= 0
in FOUR dimensions with symmetric (4D angular average, radial integral last) integration, i.e. the regulator
common to all levels of the tower.  No import of calc/trackSC2, calc/refSC2, calc/refFF.

  Gamma4(e1,e2,e3,e4; p) = - sum_{6 orderings s of legs 2,3,4} int d^4l/pi^2
        tr[ e1/ S(l) e_s2/ S(l-p_s2) e_s3/ S(l-p_s2-p_s3) e_s4/ S(l+p1) ],   S(l) = 1/(i l/ + m),  sum p_i = 0,
  normalized so that Gamma4(a,a,a,a)/4! -> -(1/4) tr[(S a/)^4] at p = 0 (the constant-field diagram of SC2 (a)).
  W(p,m) := Gamma4(a,a,a,a)/(4! (a^2)^2)                      (constant field: per level -1/6, pointwise 0 at m = 0)
  D(p,m) := Gamma4(p1,a,a,a)/(3 (p1.a) a^2)                   (Ward-identity contraction: isolates the local term)
  If Gamma4 = c' (dd + dd + dd) + (transverse part), then D = c' and the (a^2)^2 coefficient is c = c'/8.

Kinematics: all p_i along e4 (collinear, no partial sum vanishing), a = a4 e4 + a1 e1.  Then the denominators depend
on (l4, |l_perp|) only; the direction of l_perp is averaged exactly with the 12 icosahedron vertices (a spherical
5-design; the numerator has degree <= 4 in l_perp), and the remaining 2D integral is done in polar coordinates
(rho, theta) with Gauss-Legendre panels split at the singular radii |q_i| and a 1/rho map for the tail.
"""
import itertools, sys
import numpy as np

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
GAM = np.array([np.block([[Z2, -1j * s_], [1j * s_, Z2]]) for s_ in (sx, sy, sz)] + [np.block([[Z2, I2], [I2, Z2]])])
for a_ in range(4):
    for b_ in range(4):
        assert np.allclose(GAM[a_] @ GAM[b_] + GAM[b_] @ GAM[a_], 2 * (a_ == b_) * np.eye(4))
phi = (1 + 5**0.5) / 2
ICO = np.array([v for s1 in (1, -1) for s2 in (1, -1) for v in ((0, s1, s2 * phi), (s1, s2 * phi, 0), (s2 * phi, 0, s1))], float)
ICO /= np.linalg.norm(ICO[0])
# design check: <n1^2> = 1/3, <n1^4> = 1/5, <n1^2 n2^2> = 1/15
assert abs((ICO[:, 0]**2).mean() - 1 / 3) < 1e-14 and abs((ICO[:, 0]**4).mean() - 0.2) < 1e-14
assert abs((ICO[:, 0]**2 * ICO[:, 1]**2).mean() - 1 / 15) < 1e-14


def slash(v):
    return np.einsum('...m,mab->...ab', v.astype(complex), GAM)


def prop(l, m):
    """S(l) = (m - i l/)/(l^2 + m^2), l of shape (..., 4)"""
    l2 = np.einsum('...m,...m->...', l, l)
    return (m * np.eye(4) - 1j * slash(l)) / (l2 + m * m)[..., None, None]


def integrand(l4, r, pz, eps, m):
    """sum over orderings and average over the direction of l_perp of -tr[...]; l4, r arrays; pz: 4 collinear momenta
    (components along e4); eps: 4 polarization 4-vectors."""
    tot = np.zeros(l4.shape)
    for nvec in ICO:
        l = np.stack([r * nvec[0], r * nvec[1], r * nvec[2], l4], axis=-1)
        e4 = np.array([0, 0, 0, 1.0])
        for s in itertools.permutations((1, 2, 3)):
            k1 = l
            k2 = l - pz[s[0]] * e4
            k3 = k2 - pz[s[1]] * e4
            k4 = l + pz[0] * e4
            M = slash(eps[0])[None] @ prop(k1, m) @ slash(eps[s[0]]) @ prop(k2, m) @ slash(eps[s[1]]) @ prop(k3, m) @ slash(eps[s[2]]) @ prop(k4, m)
            tot += -np.einsum('...aa->...', M).real
    return tot / len(ICO)


def gl(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def integrate(pz, eps, m, nr=32, nth=64):
    """int d^4l/pi^2 = (4 pi/pi^2) int rho^3 drho int_0^pi sin^2(theta) dtheta <...>"""
    q = sorted(set([0.0] + [abs(x) for x in (pz[0], pz[1], pz[2], pz[3], pz[1] + pz[2], pz[1] + pz[3], pz[2] + pz[3])] + [m]))
    q = [x for x in q if x > 1e-12]
    edges = [0.0] + q + [3 * max(q), 10 * max(q)]
    th, wth = [], []
    for a_, b_ in ((0, np.pi / 2), (np.pi / 2, np.pi)):
        x, w = gl(nth // 2, a_, b_); th.append(x); wth.append(w)
    th = np.concatenate(th); wth = np.concatenate(wth)
    tot = 0.0
    for a_, b_ in zip(edges[:-1], edges[1:]):
        rho, wr = gl(nr, a_, b_)
        R, T = np.meshgrid(rho, th, indexing='ij')
        f = integrand(R * np.cos(T), R * np.sin(T), pz, eps, m)
        tot += np.einsum('i,j,ij->', wr * rho**3, wth * np.sin(th)**2, f)
    # tail: rho = R0/t, t in (0,1]; rho^3 drho = R0^4 t^-5 dt
    R0 = edges[-1]
    t, wt = gl(nr, 0.0, 1.0)
    rho = R0 / t
    R, T = np.meshgrid(rho, th, indexing='ij')
    f = integrand(R * np.cos(T), R * np.sin(T), pz, eps, m)
    inner = np.einsum('j,ij->i', wth * np.sin(th)**2, f)
    tot += np.sum(wt * R0**4 * t**-5 * inner)
    return 4 / np.pi * tot


def W(pz, a, m, **kw):
    a2 = a @ a
    return integrate(pz, [a, a, a, a], m, **kw) / (24 * a2**2)


def Dw(pz, a, m, **kw):
    e4 = np.array([0, 0, 0, 1.0])
    p1 = pz[0] * e4
    return integrate(pz, [p1, a, a, a], m, **kw) / (3 * (p1 @ a) * (a @ a))


if __name__ == "__main__":
    a = np.array([0.6, 0.0, 0.0, 0.8])
    base = np.array([1.0, 0.7, -0.4, -1.3])
    print("conventions: -1/4 tr[(S a/)^4], 4D angular average, vs SC2's closed form -m^4/(l^2+m^2)^4 (a^2 = 1):")
    for (L_, m_) in ((0.7, 1.0), (2.0, 0.5)):
        # 4D angular average at p = 0: here the integrand depends on the 4D direction; average theta with sin^2 weight
        th, wth = gl(200, 0, np.pi)
        f = integrand(L_ * np.cos(th), L_ * np.sin(th), np.zeros(4), [a] * 4, m_)
        avg = np.sum(wth * np.sin(th)**2 * f) / (np.pi / 2) / 24
        print("   |l| = %.1f, m = %.1f : %.12f   closed form %.12f" % (L_, m_, avg, -m_**4 / (L_**2 + m_**2)**4))
    print("\n(A) p = 0: W(0,m) for m > 0 (expected -1/6 for every m);  m = 0: the integrand vanishes identically (pointwise 0)")
    for m_ in (0.5, 1.0, 3.0):
        print("   m = %.1f : W = %.9f" % (m_, W(np.zeros(4), a, m_)))
    th, wth = gl(200, 0, np.pi)
    f0 = integrand(1.3 * np.cos(th), 1.3 * np.sin(th), np.zeros(4), [a] * 4, 0.0)
    print("   m = 0, p = 0: angular-averaged integrand at |l| = 1.3:  %.2e" % (np.sum(wth * np.sin(th)**2 * f0) / (np.pi / 2)))
    print("\n(B) Ward-identity contraction D(p,m) = Gamma4(p1,a,a,a)/(3 p1.a a^2) at p != 0; local term c = D/8 (claim -1/6 for ALL m >= 0)")
    for m_ in (0.0, 0.3, 1.0, 3.0):
        for sc in (1.0, 0.1):
            d_ = Dw(sc * base, a, m_)
            print("   m = %.1f, p = %.1f x (1, 0.7, -0.4, -1.3) e4 :  D = %.8f   c = D/8 = %.8f   c + 1/6 = %+.1e" % (m_, sc, d_, d_ / 8, d_ / 8 + 1 / 6))
    d2 = Dw(np.array([0.9, -0.2, 0.55, -1.25]), np.array([0.3, 0.0, 0.0, -0.95]), 0.0)
    print("   m = 0, second configuration p = (0.9,-0.2,0.55,-1.25) e4, a = (0.3,0,0,-0.95): c = %.8f" % (d2 / 8))
    print("   grid test (m = 0, nr = 96, nth = 192; default nr = 32, nth = 64): c = %.8f" % (Dw(base, a, 0.0, nr=96, nth=192) / 8))
    print("\n(C) full contraction W(p,m) = c + W_inv: massless level is scale invariant and NOT c; massive levels -> c as p -> 0 like p^4/m^4")
    for sc in (1.0, 0.3, 0.1, 0.01):
        print("   m = 0, p scale %.2f : W = %.8f   W_inv = W + 1/6 = %+.8f" % (sc, W(sc * base, a, 0.0), W(sc * base, a, 0.0) + 1 / 6))
    prev = None
    for sc in (0.8, 0.4, 0.2, 0.1):
        w = W(sc * base, a, 1.0) + 1 / 6
        print("   m = 1, p scale %.2f : W_inv = W + 1/6 = %+.3e   W_inv/scale^4 = %+.6f" % (sc, w, w / sc**4))
    a_perp = np.array([1.0, 0, 0, 0])
    print("   m = 0, transverse polarization a = e1 (a.p_i = 0): W_inv = %+.8f ; a = e4 (longitudinal, pure gauge): W_inv = %+.2e"
          % (W(base, a_perp, 0.0) + 1 / 6, W(base, np.array([0, 0, 0, 1.0]), 0.0) + 1 / 6))

    # (D) the tower: levels m_k^2 = 2 omega k, weights g_k/2 per Dirac level, coth^n(x) = sum_k g_k e^{-2kx}
    def gk(n, K):
        b1 = [1.0]; b2 = [1.0]
        for j in range(1, K + 1):
            b1.append(b1[-1] * (n - j + 1) / j)            # (1+z)^n
            b2.append(b2[-1] * (n + j - 1) / j)            # (1-z)^-n
        return np.convolve(b1, b2)[:K + 1]
    print("\n(D) tower, omega = 1: local term = c sum_{k>=0} g_k/2 ; invariant remainder = sum_{k>=1} (g_k/2) W_inv(p, m_k)")
    for n_ in (-0.5, -0.1):
        K = 400000
        g = gk(n_, K)
        # sum g_k is only CONDITIONALLY convergent: besides the k^(n-1) tail, g_k has the alternating tail
        # 2^-n (-1)^k k^(|n|-1)/Gamma(-n) (see c2_tower.py; referee SC3).  K and K/2 are both even, so the alternating
        # part of S_K is a smooth power at even K (equal to K^n at n = -1/2, subleading for n > -1/2); fit s(K) = s_inf + B K^n
        s_ = np.cumsum(g)
        k1, k2 = K // 2, K
        tail_fit = (s_[k2] - s_[k1]) / (k2**n_ - k1**n_)   # s(K) = s_inf + B K^n
        sinf = s_[k2] - tail_fit * k2**n_
        print("   n = %.1f : g_0 = %.1f, sum_{k>=0} g_k (extrapolated, Abel value 0) = %+.2e  => local term %+.2e ; pointwise p = 0 diagram (zero mode dropped): %+.6f"
              % (n_, g[0], sinf, -sinf / 12, -(sinf - g[0]) / 12))
        for sc in (0.4, 0.2, 0.1):
            KK = 8
            w = [W(sc * base, a, np.sqrt(2.0 * k)) + 1 / 6 for k in range(1, KK + 1)]
            C4 = w[-1] * (2.0 * KK)**2                     # W_inv ~ C4 (p^4)/m^4 for the last level
            tail = sum(g[k] / 2 * C4 / (2.0 * k)**2 for k in range(KK + 1, K + 1))
            tw = sum(g[k] / 2 * w[k - 1] for k in range(1, KK + 1)) + tail
            print("      p scale %.1f : tower invariant remainder = %+.3e  (/scale^4 = %+.5f; tail beyond k = %d: %+.1e)   zero mode W_inv/2 = %+.6f"
                  % (sc, tw, tw / sc**4, KK, tail, 0.5 * (W(sc * base, a, 0.0) + 1 / 6)))
