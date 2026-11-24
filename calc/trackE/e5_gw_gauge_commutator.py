"""Track E, script 5: formal identities for a GW-type operator with field-independent R (finite-matrix model).

Model: V = C^2 (chirality) (x) C^n ("position").  g5 = s3 (x) 1.
  S_chi : any matrix anticommuting with g5 (plays the role of S_chi[A]);   R : any matrix commuting with g5.
  D = (S_chi + R/2)^(-1).
Checks
 (a) GW relation {g5, D} = D g5 R D and  D ghat5 = - g5 D,  ghat5 = g5 (1 - R D),  ghat5^2 = 1.
 (b) The Jacobian of the deformed transformation vanishes identically: tr g5 + tr ghat5 = 0   (finite matrices).
 (c) Under a 'gauge transformation' S_chi -> S_chi + i eps [w, S_chi] with R held fixed (w = 1 (x) w_n hermitian),
         d/d eps ln det D = (i/2) tr( w [R, D] ),
     and ghat5 is covariant iff [w, R] = 0:   delta ghat5 - i[w, ghat5] = i g5 (1 - R D/2) [w, R] D   to first order.
"""
import numpy as np
rng = np.random.default_rng(11)
n = 7
s3 = np.diag([1.0, -1.0]); g5 = np.kron(s3, np.eye(n)); one = np.eye(2 * n)
def rnd(m): return rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
def odd():   # anticommutes with g5: off-diagonal blocks
    X = np.zeros((2 * n, 2 * n), complex); X[:n, n:] = rnd(n); X[n:, :n] = rnd(n); return X
def even():  # commutes with g5
    X = np.zeros((2 * n, 2 * n), complex); X[:n, :n] = rnd(n); X[n:, n:] = rnd(n); return X
Schi = odd(); R = 0.3 * even()
D = np.linalg.inv(Schi + R / 2)
gh = g5 @ (one - R @ D)
assert np.allclose(g5 @ D + D @ g5, D @ g5 @ R @ D) and np.allclose(D @ gh, -g5 @ D) and np.allclose(gh @ gh, one)
assert abs(np.trace(g5) + np.trace(gh)) < 1e-10
wn = rnd(n); wn = wn + wn.conj().T; w = np.kron(np.eye(2), wn)
eps = 1e-6
def Dof(e): return np.linalg.inv(Schi + 1j * e * (w @ Schi - Schi @ w) + R / 2)
num = (np.log(np.linalg.det(Dof(eps))) - np.log(np.linalg.det(Dof(-eps)))) / (2 * eps)
ana = 0.5j * np.trace(w @ (R @ D - D @ R))
assert abs(num - ana) < 1e-6 * max(1, abs(ana)), (num, ana)
dgh = (g5 @ (one - R @ Dof(eps)) - g5 @ (one - R @ Dof(-eps))) / (2 * eps)
lhs = dgh - 1j * (w @ gh - gh @ w)
rhs = 1j * g5 @ (one - R @ D / 2) @ (w @ R - R @ w) @ D
assert np.allclose(lhs, rhs, atol=1e-6)
# if R is a multiple of the identity (lattice R = a), everything is covariant and det D is invariant
Rl = 0.3 * one; Dl = np.linalg.inv(Schi + Rl / 2)
assert abs(np.trace(w @ (Rl @ Dl - Dl @ Rl))) < 1e-12
print(f"e5: GW identities, vanishing Jacobian, d ln det D = (i/2) tr(w[R,D]) = {ana:.4f} (numerical {num:.4f}), "
      "and non-covariance i g5 (1-RD/2)[w,R] D verified")
