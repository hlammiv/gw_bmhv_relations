"""Track C, new calculation, part 1: algebra of the covariant operator with field-independent
EVANESCENT-ONLY R (referee loophole).   Minkowski conventions of the note.

  X  = i Dbar-slash   (4-dim covariant Dirac operator, {g5,X}=0)
  K  = i dhat-slash   (evanescent, field independent, [g5,K]=0, {X,K}=0, K^2 = khat^2 = -t, t>0)
  D_V = X + K,   S_V = (X+K)/(X^2-t),   S_odd = X/(X^2-t)
  D' := (S')^{-1},   S' = S_odd + lam*K,    R = 2 lam K     [(a) lam=0,  (b) lam = c/(2 mu^2)]

Finite-dimensional model: X = X0 (x) tau3 with X0 odd under g5, K = i sqrt(t) 1 (x) tau1.
Tested (all are exact operator identities, valid for any background):
 (1) {g5,D'} = D' g5 R D',  R = 2 lam K commutes with g5 and with every 'gauge' U = u (x) 1
 (2) covariance  D'[U X U^-1] = U D'[X] U^-1
 (3) S'^2 = X^2/(X^2-t)^2 - lam^2 t  (a function of X^2 only), and
     X^2 - lam^2 t (X^2-t)^2 = -lam^2 t (X^2 - t w_+)(X^2 - t w_-),
     w_pm = [2g+1 pm sqrt(4g+1)]/(2g),  g = lam^2 t^2,  w_+ w_- = 1
 (4) determinant:  ln det D' = ln det(X^2-t) - (1/2) ln det(X^2-m_+^2) - (1/2) ln det(X^2-m_-^2) + const
     i.e.  (Dirac fermion of mass^2 t) x (two Dirac "ghosts" of weight -1/2, masses^2 m_pm^2 = t w_pm);
     for lam = 0:  det D' = det(X^2-t)/det(X)      (one massless weight -1/2 ghost, 1/X nonlocality)
 (5) Luscher Jacobian:  -(1/2) Tr[g5 R D'] = -(4g+1)^(-1/2) Tr g5 [ m_+^2/(X^2-m_+^2) - m_-^2/(X^2-m_-^2) ]
     (uses Tr g5 = 0)
 (6) free operator (8x8 gamma matrices): D'_0 = (pbar-slash p^2 + lam phat-slash p^4)/(pbar^2 + lam^2 phat^2 p^4)
"""
import numpy as np
rng = np.random.default_rng(11)
N = 5
Z = np.zeros((N, N))
def rnd():
    return rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))
b = rnd()
X0 = np.block([[Z, b], [b.conj().T, Z]])                 # odd, hermitian
g50 = np.kron(np.diag([1., -1.]), np.eye(N))
t3 = np.diag([1., -1.]); t1 = np.array([[0, 1.], [1, 0]])
X = np.kron(X0, t3); g5 = np.kron(g50, np.eye(2)); One = np.eye(4*N)
inv = np.linalg.inv
acom = lambda A, B: A@B + B@A
err = {}
t = 0.37
K = 1j*np.sqrt(t)*np.kron(np.eye(2*N), t1)
assert np.allclose(acom(X, K), 0) and np.allclose(K@K, -t*One) and np.allclose(K@g5, g5@K)
def Dprime(Xm, lam):
    return inv(Xm@inv(Xm@Xm - t*One) + lam*K)
for lam in (0.0, 0.8):
    tag = f"lam={lam}"
    D = Dprime(X, lam); S = inv(D); R = 2*lam*K
    err['1 GW ' + tag] = np.abs(acom(g5, D) - D@g5@R@D).max()
    u = np.linalg.qr(rnd())[0]; u = np.block([[u, Z], [Z, np.linalg.qr(rnd())[0]]])   # commutes with g5
    U = np.kron(u, np.eye(2))
    err['1 [R,U] ' + tag] = np.abs(R@U - U@R).max()
    err['2 covariance ' + tag] = np.abs(Dprime(U@X@inv(U), lam) - U@D@inv(U)).max()
    X2 = X@X; a = inv(X2 - t*One)
    err['3 S^2 ' + tag] = np.abs(S@S - (X2@a@a - lam**2*t*One)).max()
    if lam:
        g = lam**2*t**2
        wp = (2*g + 1 + np.sqrt(4*g + 1))/(2*g); wm = (2*g + 1 - np.sqrt(4*g + 1))/(2*g)
        mp2, mm2 = t*wp, t*wm
        err['3 roots'] = np.abs(X2 - lam**2*t*(X2 - t*One)@(X2 - t*One)
                                + lam**2*t*(X2 - mp2*One)@(X2 - mm2*One)).max()
        err['3 w+w-=1'] = abs(wp*wm - 1)
        ld = lambda M: np.linalg.slogdet(M)[1]
        # |det D'|^2 = det(X2-t)^2 / |det(lam^2 t (X2-m+^2)(X2-m-^2))|
        err['4 det'] = abs(2*ld(D) - (2*ld(X2 - t*One) - ld(X2 - mp2*One) - ld(X2 - mm2*One)
                                      - 4*N*np.log(lam**2*t)))
        lhs = -0.5*np.trace(g5@R@D)
        rhs = -(4*g + 1)**-0.5*np.trace(g5@(mp2*inv(X2 - mp2*One) - mm2*inv(X2 - mm2*One)))
        err['5 Jacobian'] = abs(lhs - rhs)
    else:
        ld = lambda M: np.linalg.slogdet(M)[1]
        err['4 det (R=0)'] = abs(ld(D) - (ld(X@X - t*One) - ld(X)))
        err['5 Jacobian (R=0) vanishes'] = abs(np.trace(g5@R@D))

# (6) free operator with genuine gamma matrices (6-dim Clifford algebra, signature +-----)
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)
I2 = np.eye(2)
def kr(*m):
    out = m[0]
    for q in m[1:]:
        out = np.kron(out, q)
    return out
E = [kr(sx, I2, I2), kr(sy, I2, I2), kr(sz, sx, I2), kr(sz, sy, I2), kr(sz, sz, sx), kr(sz, sz, sy)]
G = [E[0]] + [1j*E[j] for j in range(1, 6)]; eta = [1, -1, -1, -1, -1, -1]
G5 = 1j*G[0]@G[1]@G[2]@G[3]
p = rng.normal(size=6)
sl = lambda idx: sum(eta[i]*p[i]*G[i] for i in idx)
pb, ph = sl(range(4)), sl((4, 5))
pb2 = sum(eta[i]*p[i]**2 for i in range(4)); ph2 = sum(eta[i]*p[i]**2 for i in (4, 5)); p2 = pb2 + ph2
lam = 0.6
S0 = pb/p2 + lam*ph
D0 = (pb*p2 + lam*ph*p2**2)/(pb2 + lam**2*ph2*p2**2)
err['6 free D0'] = np.abs(S0@D0 - np.eye(8)).max()
err['6 free GW'] = np.abs(acom(G5, D0) - D0@G5@(2*lam*ph)@D0).max()
for k, v in err.items():
    print(f"{k:32s} deviation {v:.2e}")
assert max(err.values()) < 1e-8
print("all identities for D' hold")
