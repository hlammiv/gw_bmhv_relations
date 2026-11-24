"""o2: gamma5-odd three-photon function of theory B with ONE bulk leg (k1, khat) and two legs at khat = 0.

Odd part = (1/2) tr4[g5 ...] Str[(-1)^F ...].  With one E(khat) the transverse factor depends only on T = t1+t2+t3 and on
the number m of DD's taken from the numerators (o1): m=0 -> S(T), m=2 -> -S'(T); for the transverse vertex c_a E,
m=1 -> R_a = -2i khat_a S'(T)/khat^2.  Loop: tr[V1 G(l-k1) V2 G(l+k3) V3 G(l)] + (2<->3).
After the Gaussian 4D loop integral (t_i = T x_i, shift l -> l - R):
  T^{mu nu rho} = 1/(32 pi^2) int d^2x [ C0 I0 + C2 I1/2 + D0 J ],
  I0 = int dT S e^{-T Delta}, I1 = int dT S e^{-T Delta}/T, J = int dT (-S') e^{-T Delta},
  khat_a U^{a nu rho} = 1/(32 pi^2) int d^2x B (2i J).
Checks:
 (1) bulk Ward identity on leg 1:  k1.T + khat.U = 0  (per orientation)
 (2) 4D vector Ward identities on legs 2, 3 (khat = 0 there)
 (3) k1.Gamma = C eps k2 k3 with C = C_cov F(lam, k), F = 2 int d^2x Delta I0  (closed form, PV reading)
 (4) F -> exp(-lam/2) at small 4D momenta (anomaly profile = zero-mode density)
 (5) lam -> 0: C -> C_cov;  S == 1 (all khat = 0, proper time, x before T): Bose symmetric, each leg C_cov/3
 (6) |C_cov| = 1/(4 pi^2) (Weyl, two conserved legs), |C_sym| = 1/(12 pi^2)  (standard ABJ normalization)
 (7) lim_{lam->0} Gamma - Gamma_sym = local term L = (i/12pi^2) eps^{mu nu rho sigma}(k2-k3)_sigma (heavy-mode PV term)
 (8) transverse current: khat.U = -k1.T exactly; U^a parallel to khat (o1(c)), so U^a = -(khat^a/khat^2) k1.T
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tf4_common import T4, T6, EPS, S_closed, Sprime_closed, simplex_rule

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)

XN, XW = simplex_rule(26)
U = np.arange(-32, 32, 0.04)          # T = e^u, trapezoid in u (integrands decay doubly exponentially)
TT = np.exp(U)


def Tints(Delta, lam, w):
    """I0, I1, J for an array of Delta; lam=None means S == 1 (analytic, I1 -> -ln Delta up to an x-independent
    constant whose coefficient integrates to zero)."""
    if lam is None:
        return 1 / Delta, -np.log(Delta), np.zeros_like(Delta)
    S = S_closed(TT, lam, w)
    Sp = Sprime_closed(TT, lam, w)
    e = np.exp(-np.outer(Delta, TT))
    du = U[1] - U[0]
    I0 = (e * (S * TT)).sum(1) * du
    I1 = (e * S).sum(1) * du
    J = (e * (-Sp * TT)).sum(1) * du
    return I0, I1, J


def orientation(k1, k2, k3, lam, w):
    """returns T[mu,nu,rho] and V[nu,rho] = khat_a U^{a nu rho} for the loop order (1,2,3)."""
    r = np.array([-k1, k3, np.zeros(4)])
    Tt = np.zeros((4, 4, 4), complex)
    V = np.zeros((4, 4), complex)
    R = XN @ r                                      # (N,4)
    Delta = XN @ np.einsum('ia,ia->i', r, r) - np.einsum('na,na->n', R, R)
    Delta = np.maximum(Delta, 1e-300)
    I0, I1, J = Tints(Delta, lam, w)
    for xn, wt, Rn, i0, i1, j in zip(XN, XW, R, I0, I1, J):
        s = r - Rn
        s1, s2, s3 = s
        C0 = (-1j)**3 * np.einsum('maxbyc,a,b,c->mxy', T6, s1, s2, s3)
        C2 = (-1j)**3 * (np.einsum('maxayc,c->mxy', T6, s3) + np.einsum('maxbya,b->mxy', T6, s2)
                         + np.einsum('mbxaya,b->mxy', T6, s1))
        D0 = (-1j) * (np.einsum('mxyc,c->mxy', T4, s3) + np.einsum('mxby,b->mxy', T4, s2)
                      + np.einsum('maxy,a->mxy', T4, s1))
        B = -(np.einsum('axby,a,b->xy', T4, s1, s2) + np.einsum('axyc,a,c->xy', T4, s1, s3)
              + np.einsum('xbyc,b,c->xy', T4, s2, s3))
        Tt += wt * (C0 * i0 + C2 * i1 / 2 + D0 * j)
        V += wt * B * (2j * j)
    return Tt / (32 * np.pi**2), V / (32 * np.pi**2)


def full(k1, k2, k3, lam, w):
    Ta, Va = orientation(k1, k2, k3, lam, w)
    Tb, Vb = orientation(k1, k3, k2, lam, w)
    return Ta, Va, Tb, Vb, Ta + np.transpose(Tb, (0, 2, 1)), Va + Vb.T


def epskk(ka, kb):
    return np.einsum('xyab,a,b->xy', EPS, ka, kb)


def coef(M, ka, kb):
    """M[nu,rho] = C eps^{nu rho a b} ka_a kb_b + residual; returns C and relative residual."""
    E = epskk(ka, kb)
    C = np.sum(M * E) / np.sum(E * E)
    return C, np.linalg.norm(M - C * E) / (abs(C) * np.linalg.norm(E) + 1e-300)


w = 1.0
rng_k2 = np.array([0.3, -0.5, 0.2, 0.7])
rng_k3 = np.array([-0.4, 0.1, 0.6, -0.2])

# ---------------------------------------------------------------- (5,6) khat = 0 everywhere: S == 1
k2, k3 = rng_k2, rng_k3
k1 = -k2 - k3
_, _, _, _, Gs, _ = full(k1, k2, k3, None, w)
c1, res1 = coef(np.einsum('m,mxy->xy', k1, Gs), k2, k3)
c2, res2 = coef(np.einsum('x,mxy->my', k2, Gs).T, k3, k1)
c3, res3 = coef(np.einsum('y,mxy->mx', k3, Gs), k1, k2)
print(f'S==1 (bare zero mode, proper time): leg divergences C1={c1:.8f} C2={c2:.8f} C3={c3:.8f}; residuals {res1:.1e} {res2:.1e} {res3:.1e}')
check('(5) S==1 Bose symmetric: C1 = C2 = C3', abs(c1 - c2) < 1e-6 * abs(c1) and abs(c1 - c3) < 1e-6 * abs(c1))
check('(6) |C_sym| = 1/(12 pi^2)', abs(abs(c1) * 12 * np.pi**2 - 1) < 1e-6, f'|C_sym| 12 pi^2 = {abs(c1)*12*np.pi**2:.8f}')
Csym = c1

# ---------------------------------------------------------------- one bulk leg
Ccov = 3 * Csym
results = []
for scale in (1.0, 0.1):
    k2, k3 = scale * rng_k2, scale * rng_k3
    k1 = -k2 - k3
    for lam in (1e-4, 0.1, 0.5, 1.0, 2.0):
        Ta, Va, Tb, Vb, G, V = full(k1, k2, k3, lam, w)
        wi1 = max(np.abs(np.einsum('m,mxy->xy', k1, Ta) + Va).max(), np.abs(np.einsum('m,mxy->xy', k1, Tb) + Vb).max())
        nrm = np.abs(np.einsum('m,mxy->xy', k1, G)).max()
        wi2 = np.abs(np.einsum('x,mxy->my', k2, G)).max()
        wi3 = np.abs(np.einsum('y,mxy->mx', k3, G)).max()
        C, res = coef(np.einsum('m,mxy->xy', k1, G), k2, k3)
        F = C / Ccov
        # closed form F = 2 int d^2x Delta I0(Delta), orientation 1 parametrization
        r = np.array([-k1, k3, np.zeros(4)])
        R = XN @ r
        Delta = XN @ np.einsum('ia,ia->i', r, r) - np.einsum('na,na->n', R, R)
        I0, _, _ = Tints(np.maximum(Delta, 1e-300), lam, w)
        Fcl = 2 * np.sum(XW * Delta * I0)
        print(f'scale={scale} lam={lam}: bulk WI {wi1/nrm:.1e}, legs 2,3 {wi2/nrm:.1e} {wi3/nrm:.1e}; '
              f'F = {F.real:+.8f}{F.imag:+.1e}i, closed {Fcl:.8f}, exp(-lam/2) = {np.exp(-lam/2):.8f}')
        check(f'(1) bulk WI leg 1, scale={scale}, lam={lam}', wi1 < 1e-7 * nrm)
        check(f'(2) vector WI legs 2,3, scale={scale}, lam={lam}', wi2 < 1e-6 * nrm and wi3 < 1e-6 * nrm)
        check(f'(3) F = closed form, scale={scale}, lam={lam}', abs(F - Fcl) < 1e-6 and res < 1e-6)
        check(f'(8) khat.U = -k1.T, scale={scale}, lam={lam}', np.abs(V + np.einsum('m,mxy->xy', k1, G)).max() < 1e-7 * nrm)
        results.append((scale, lam, F.real, Fcl, G))
        if scale == 0.1:
            check(f'(4) F ~ exp(-lam/2) at small 4D momenta, lam={lam}', abs(F.real - np.exp(-lam / 2)) < 0.02,
                  f'rel. dev {(F.real/np.exp(-lam/2)-1):+.2e}')
        if lam == 1e-4 and scale == 1.0:
            check('(5) lam -> 0: C -> C_cov = 3 C_sym', abs(F - 1) < 2e-3, f'F-1 = {F.real-1:+.2e}')
            L = G - Gs
            Lpred = 1j / (12 * np.pi**2) * np.einsum('mxys,s->mxy', EPS, k2 - k3)
            dev = np.abs(L - Lpred).max() / np.abs(Lpred).max()
            check('(7) heavy-mode local term L = (i/12pi^2) eps (k2-k3)', dev < 5e-3, f'rel. dev {dev:.1e} (O(lam^1/2) expected)')

# F at small momenta: scan in lam, ratio to exp(-lam/2)
print('\nF(lam, k) / exp(-lam/2) at the two momentum scales:')
for (scale, lam, F, Fcl, _) in results:
    print(f'   scale {scale:4.2f}  lam {lam:6.4f}:  F = {F:.6f},  F/exp(-lam/2) = {F/np.exp(-lam/2):.6f}')

# T-integration accuracy check against scipy.quad at a few Delta
from scipy.integrate import quad
for Dl in (1e-3, 0.3, 2.0):
    lam = 0.5
    i0, i1, j = Tints(np.array([Dl]), lam, w)
    q0 = quad(lambda T: S_closed(T, lam, w) * np.exp(-T * Dl), 0, np.inf, limit=400)[0]
    qj = quad(lambda T: -Sprime_closed(T, lam, w) * np.exp(-T * Dl), 0, np.inf, limit=400)[0]
    check(f'T-quadrature vs quad, Delta={Dl}', abs(i0[0] - q0) < 1e-8 * abs(q0) and abs(j[0] - qj) < 1e-9)

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
