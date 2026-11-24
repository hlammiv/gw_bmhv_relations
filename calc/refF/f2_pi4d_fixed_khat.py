"""Referee F, script 2: 4D vacuum polarisation of the local-R operator at FIXED |khat| = m, external p != 0.
Run: python3 f2_pi4d_fixed_khat.py
Euclidean, 8x8 gamma matrices (4 barred + 1 hatted direction), tr normalised to tr 1 = 4.
   S_M(k)  = -i (kslash + M ghat)/(k^2+M^2)                  (BMHV mode of mass M)
   S'_0(k) = -i kslash/(k^2+m^2) + i rho m ghat,   D'_0 = S'_0^{-1}
   B_M^{mu nu}(q) = int d^4k/(2pi)^4 tr[g^mu S_M(k) g^nu S_M(k+q)]       (W_2 = -(1/2) B A A)
Ghost decomposition (Track C eq. (PV), Track A eq. (PV)):  B' = 2 B_m - B_M1 - B_M2.
4D integration: ball centred on the symmetric routing (k = l - q/2), angular integral done exactly first
(symmetric integration).  q = (Q,0,0,0):  B^{11} = longitudinal,  (trace - B^{11})/3 = B^{22}.
Tests
 (1) q_nu B'^{mu nu} != 0 at fixed m:   B'^{11} = -(sum c_i M_i^2)/(8 pi^2) = +1/(8 pi^2 rho^2 m^2), for every q.
 (2) B'^{22} - B'^{11} = -(Q^2/(12 pi^2)) [2P(m^2) - P(M1^2) - P(M2^2)],  P = -6 int x(1-x) ln(M^2 + x(1-x)Q^2).
 (3) the same from the Feynman rules of D' itself (2T'-U' of Track A, now in 4D) on a finite ball: not convergent
     term by term; reported for information.
"""
import numpy as np
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex); I2 = np.eye(2)
def kr(*ms):
    o = ms[0]
    for x in ms[1:]: o = np.kron(o, x)
    return o
E = [kr(sx, I2, I2), kr(sy, I2, I2), kr(sz, sx, I2), kr(sz, sy, I2), kr(sz, sz, sx), kr(sz, sz, sy)]
G = E[:4]; GH = E[4]; G5 = G[0]@G[1]@G[2]@G[3]
assert np.allclose(G5@G5, np.eye(8)) and all(np.allclose(G5@g, -g@G5) for g in G) and np.allclose(G5@GH, GH@G5) and all(np.allclose(GH@g, -g@GH) for g in G)

def Mroots(m, rho):
    s = np.sqrt(1 + 4*rho**2*m**4)
    return (s - 1)/(2*rho*m), (s + 1)/(2*rho*m)

def grid(nr, nth, R0, Rmax=None):
    """Rmax=None: composite Gauss-Legendre on dyadic panels [0,R0/8,R0/4,...,R0*2^12] (tail beyond is O(1e-7) relative
    once the weights sum to zero; a rational map to infinity loses the sum-rule cancellation to roundoff)."""
    x, w = np.polynomial.legendre.leggauss(48); x = (x + 1)/2; w = w/2
    edges = [0.0] + [R0*2.0**k for k in range(-3, 13)] if Rmax is None else list(np.linspace(0, Rmax, max(2, nr//48) + 1))
    r = np.concatenate([a + (b - a)*x for a, b in zip(edges[:-1], edges[1:])]); wr = np.concatenate([(b - a)*w for a, b in zip(edges[:-1], edges[1:])])
    j = np.arange(1, nth + 1); th = j*np.pi/(nth + 1); wth = np.pi/(nth + 1)*np.sin(th)**2      # Gauss-Chebyshev (2nd kind): int_0^pi sin^2 th f
    Rg, Tg = np.meshgrid(r, th, indexing='ij')
    W = (wr*r**3)[:, None]*wth[None, :]*4*np.pi/(2*np.pi)**4
    return Rg.ravel(), Tg.ravel(), W.ravel()

def slash(k1, k2):                       # k = (k1, k2, 0, 0)
    return k1[:, None, None]*G[0][None] + k2[:, None, None]*G[1][None]
def SM(k1, k2, M):
    return -1j*(slash(k1, k2) + M*GH[None])/(k1*k1 + k2*k2 + M*M)[:, None, None]
tr = lambda X: np.trace(X, axis1=1, axis2=2)/2

def Bghost(Q, masses, weights, nr=3000, nth=160, R0=2.0):
    """returns (B11, B22) of sum_i w_i B_{M_i}; angular integral first at each radius."""
    l, th, W = grid(nr, nth, R0)
    k1 = l*np.cos(th) - Q/2; k2 = l*np.sin(th); q1 = k1 + Q
    tot11 = 0; tottr = 0
    for M, c in zip(masses, weights):
        S0, S1 = SM(k1, k2, M), SM(q1, k2, M)
        f11 = tr(G[0][None]@S0@G[0][None]@S1)
        ftr = sum(tr(g[None]@S0@g[None]@S1) for g in G)
        tot11 = tot11 + c*f11; tottr = tottr + c*ftr
    B11 = np.sum(W*tot11); Btr = np.sum(W*tottr)
    return B11.real, ((Btr - B11)/3).real

def P(Q2, M2):
    x, w = np.polynomial.legendre.leggauss(200); x = (x + 1)/2; w = w/2
    return -6*np.sum(w*x*(1 - x)*np.log(M2 + x*(1 - x)*Q2))

print("(1),(2): ghost decomposition 2B_m - B_M1 - B_M2 at fixed m, 4D symmetric integration")
print("   m     rho    Q     B'11 (longitudinal)   1/(8pi^2 rho^2 m^2)    B'22-B'11            -(Q^2/12pi^2)[2P-P-P]")
worst = 0
for (m, rho, Q) in ((0.7, 1.0, 0.9), (0.7, 1.0, 2.3), (1.5, 0.6, 0.9), (0.4, 2.0, 1.4), (0.25, 1.0, 1.0)):
    M1, M2 = Mroots(m, rho)
    B11, B22 = Bghost(Q, (m, M1, M2), (2, -1, -1), R0=max(2.0, M2))
    pred_long = 1/(8*np.pi**2*rho**2*m**2)
    pred_tr = -(Q*Q/(12*np.pi**2))*(2*P(Q*Q, m*m) - P(Q*Q, M1*M1) - P(Q*Q, M2*M2))
    print(f"   {m:<5} {rho:<5} {Q:<5} {B11:+.9f}        {pred_long:+.9f}         {B22 - B11:+.9f}        {pred_tr:+.9f}")
    worst = max(worst, abs(B11 - pred_long)/pred_long, abs(B22 - B11 - pred_tr)/abs(pred_tr))
print(f"   worst relative deviation: {worst:.2e}")
assert worst < 2e-4
print("   => at fixed khat the two-point function is NOT transverse:  q_mu B'^{mu nu} = q^nu /(8 pi^2 rho^2 m^2),")
print("      a q-independent photon mass term ~ M2^2 (the heavy ghost), because sum c_i M_i^2 = -1/(rho^2 m^2) != 0.")
print("      Control: a single Dirac loop (weights (1,) and (1,-1) with the SAME surface rule):")
for masses, weights, lab in (((0.7,), (1,), "one massive loop, R0 fixed (quadratically divergent; value is the cutoff term)"),
                             ((0.7, 1.9), (1, -1), "PV pair m=0.7, M=1.9")):
    B11, B22 = Bghost(0.9, masses, weights)
    print(f"      {lab}: B11 = {B11:+.6f}   prediction -(sum c M^2)/(8pi^2) = {-(sum(c*M*M for M, c in zip(masses, weights)))/(8*np.pi**2):+.6f}" if len(masses) > 1 else f"      {lab}: B11 = {B11:+.4f} (not meaningful)")

print("(3): direct Feynman rules of D' (2T' - U'), 4D, finite ball of radius Rmax (symmetric routing)")
oddp = lambda X: (X - G5[None]@X@G5[None])/2
def Dp0(k1, k2, m, rho):
    return np.linalg.inv(-1j*slash(k1, k2)/(k1*k1 + k2*k2 + m*m)[:, None, None] + 1j*rho*m*GH[None])
def direct(Q, m, rho, Rmax, nr=500, nth=100):
    l, th, W = grid(nr, nth, None, Rmax)
    k1 = l*np.cos(th) - Q/2; k2 = l*np.sin(th); q1 = k1 + Q
    S0, SQ = SM(k1, k2, m), SM(q1, k2, m); D0, DQ = Dp0(k1, k2, m, rho), Dp0(q1, k2, m, rho)
    out = []
    for gs in ([G[0]], G):
        v = 0
        for g in gs:
            T = tr(D0@oddp(S0@g[None]@SQ@g[None]@S0)); U = tr(D0@oddp(S0@g[None]@SQ)@DQ@oddp(SQ@g[None]@S0))
            v = v + (2*T - U)
        out.append(np.sum(W*v).real)
    M1, M2 = Mroots(m, rho)
    gh = []
    for gs in ([G[0]], G):
        v = 0
        for g in gs:
            v = v + sum(c*tr(g[None]@SM(k1, k2, M)@g[None]@SM(q1, k2, M)) for M, c in ((m, 2), (M1, -1), (M2, -1)))
        gh.append(np.sum(W*v).real)
    return out[0], (out[1] - out[0])/3, gh[0], (gh[1] - gh[0])/3
m, rho, Q = 0.7, 1.0, 0.9
print(f"   m={m} rho={rho} Q={Q}:   Rmax    direct B11    direct B22    | ghost B11     ghost B22   (same ball)")
for Rmax in (20., 40., 80., 160.):
    d11, d22, g11, g22 = direct(Q, m, rho, Rmax, nr=900, nth=140)
    print(f"                           {Rmax:<6} {d11:+.6f}    {d22:+.6f}    | {g11:+.6f}    {g22:+.6f}")
