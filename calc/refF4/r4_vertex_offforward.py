"""Theory B vertex Lambda^mu_00(p',p) at zero transverse momentum of the external photon (khat_e = 0), p' != p,
Feynman gauge, derived in the report from the level decomposition (two internal propagators, 0-form and 1-form blocks).
Projection P1 = sum_mu tr(gamma_mu Lambda^mu)/4 in units i e^2 (4pi)^(-2-n/2).
Integrand (s, t1, t2; rho = s+T, T = t1+t2, u = e^{-2wT}, tau = (1-u)/2w, Q = q0.q0' + 2/rho):
  Lam_P1 = int ds dt1 dt2 rho^-2 (s+tau)^(-n/2) e^-Delta [4Q + 4n u/(s+tau) + 2n u Q + 4n(2w u + n u^2/(2(s+tau)))]
DR (omega -> 0): u = 1, tau = T, no 2wu term.
Checks: (i) at p' = p the projection obeys the Ward identity P1 = 4A + 2 p^2 dA/dp^2 with the Sigma_00 of r1 (here
compared through the n-derivatives at n = 0 of the omega-dependent parts);  (ii) D(n) = Lam - Lam_DR is O(n): D(0) = 0
identically, D'(0) is a convergent integral, evaluated here for off-forward kinematics."""
import numpy as np
from numpy.polynomial.legendre import leggauss

def grid(N):
    a, wa = leggauss(N); return (a + 1) / 2, wa / 2

def Dprime(w, p2, pp2, pdp, Nr=500, Ns=160, Nz=80):
    """d/dn at n=0 of (Lam_P1(omega) - Lam_P1(DR))."""
    lr, wl = leggauss(Nr); lr = -25 + (lr + 1) / 2 * 37; wl = wl / 2 * 37
    sg, ws = grid(Ns); zz, wz = grid(Nz)
    # map sigma with sigma = y^2 near 0, and 1-sigma near 1 via tanh-sinh-ish: use y in (0,1), sigma = 3y^2-2y^3
    y = sg; sig = 3 * y**2 - 2 * y**3; jac_s = 6 * y - 6 * y**2
    Z = zz[None, :]; S = sig[:, None]
    x2 = S * Z; x3 = S * (1 - Z); x1 = 1 - S
    # q0 = (1-x2) p - x3 p',  q0' = (1-x3) p' - x2 p
    q0q0 = (1 - x2) * (1 - x3) * pdp - (1 - x2) * x2 * p2 - x3 * (1 - x3) * pp2 + x2 * x3 * pdp
    Dl = x1 * x2 * p2 + x1 * x3 * pp2 + x2 * x3 * (p2 + pp2 - 2 * pdp)
    W2 = (ws * jac_s)[:, None] * wz[None, :] * S   # dx2 dx3 = sigma dsigma dz
    tot = 0.0
    for L, wL in zip(lr, wl):
        r = np.exp(L)
        T = S * r; s = x1 * r
        u = np.exp(-2 * w * T); tau = -np.expm1(-2 * w * T) / (2 * w)
        Q = q0q0 + 2 / r
        f = (2 * Q * np.log1p((T - tau) / (s + tau)) + 4 * u / (s + tau) - 4 / (s + T) + 2 * Q * (u - 1) + 8 * w * u)
        # measure: ds dt1 dt2 = rho^2 drho dx2 dx3, times rho^-2 ; drho = rho dL
        tot += wL * r * np.sum(W2 * np.exp(-Dl * r) * f)
    return tot

for w in [1.0, 5.0]:
    for kin in [(1.0, 1.0, 1.0), (1.0, 1.3, 0.8), (1.0, 2.0, 0.3)]:
        a = Dprime(w, *kin); b = Dprime(w, *kin, Nr=700, Ns=220, Nz=110)
        print('omega=%.0f  (p^2, p\'^2, p.p\')=%s  D\'(0) = %.6f  (finer grid %.6f)' % (w, kin, a, b))
# Ward check at p'=p: P1 = 4A + 2 p^2 A';  for the omega-dependent part D_A(n) = n D_A'(0): D_P1'(0) = 4 D_A'(0) + 2 p^2 d D_A'(0)/dp^2
import sys; sys.path.insert(0, '.')
from common import q2
def DA1(w, p2):
    def fF(x, T):
        s, t = x * T, (1 - x) * T
        beta = -np.expm1(-2 * w * t); tau = beta / (2 * w)
        return s / T**3 * np.exp(-x * (1 - x) * T * p2) * (np.log1p((t - tau) / (s + tau)) - beta)
    return q2(fF)
for w in [1.0, 5.0]:
    h = 1e-3
    lhs = Dprime(w, 1.0, 1.0, 1.0, Nr=700, Ns=220, Nz=110)
    rhs = 4 * DA1(w, 1.0) + 2 * (DA1(w, 1 + h) - DA1(w, 1 - h)) / (2 * h)
    print('Ward check omega=%.0f p\'=p: D_P1\'(0) = %.6f   4 D_A\'(0) + 2 p^2 dD_A\'(0)/dp^2 = %.6f' % (w, lhs, rhs))
