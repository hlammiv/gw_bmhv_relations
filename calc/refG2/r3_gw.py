"""Referee (own code): (d) O(g) GW obstruction R1 ~ 1/|p'| (4D momentum space) and a 2D non-perturbative look at
R[U] = 1/2 g5 D^-1 {g5,D} D^-1 for the gauged cut-out operator; (e) Chiu-type D' = Dov (1+(R'-1/2)Dov)^-1 in 2D U(1).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from r1_sigma4d import step

# ---------------- (d) 4D momentum space ----------------
s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
I2 = np.eye(2)
g = [np.kron(s[0], s[k]) for k in range(3)] + [np.kron(s[1], I2)]
g5 = g[0] @ g[1] @ g[2] @ g[3]
for a in range(4):
    for b in range(4):
        assert np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * (a == b) * np.eye(4))
assert np.allclose(g5 @ g5, np.eye(4))
l0, l1 = 0.5, 2.0
f = lambda l: float(0.5 * l * step((l - l0) / (l1 - l0))[0])
lam = lambda p: float(np.sum(4 * np.sin(p / 2)**2))
def dd(a, b, h=1e-6):
    return (f(a) - f(b)) / (a - b) if abs(a - b) > 1e-7 else (f(a + h) - f(a - h)) / (2 * h)
D0 = lambda p: sum(1j * g[m] * np.sin(p[m]) for m in range(4)) + f(lam(p)) * np.eye(4)
def R0(p):
    w = f(lam(p)); return w / (np.sum(np.sin(p)**2) + w * w)
def D1(mu, pp, p):
    th = (pp[mu] + p[mu]) / 2
    return 1j * g[mu] * np.cos(th) + dd(lam(pp), lam(p)) * 2 * np.sin(th) * np.eye(4)
rng = np.random.default_rng(7)
print("(d) 4D: |R1(t e, p)| (max over mu), cut (0.5,2)")
for trial in range(3):
    p = rng.uniform(-2.5, 2.5, 4); e = rng.normal(size=4); e /= np.linalg.norm(e)
    row = []
    for t in (0.1, 0.01, 0.001):
        pp = t * e; best = 0
        for mu in range(4):
            V = D1(mu, pp, p)
            X = g5 @ V + V @ g5 - 2 * (V @ g5 * R0(p) @ D0(p) + D0(pp) @ g5 * R0(pp) @ V)
            R1 = g5 @ np.linalg.inv(D0(pp)) @ X @ np.linalg.inv(D0(p)) / 2
            assert np.allclose(2 * D0(pp) @ g5 @ R1 @ D0(p), X)
            best = max(best, np.max(np.abs(R1)))
        row.append(best)
    print(f"   p={np.round(p,2)}  R0(p)={R0(p):.3f}  t|R1| at t=0.1,0.01,0.001: " + " ".join(f"{t*x:.4f}" for t, x in zip((0.1, 0.01, 0.001), row)))

# ---------------- 2D lattice machinery ----------------
sx, sy, sz = s
gam = [sx, sy]; G5 = sz
def lattice(L, A, bc=(1, 1)):
    """A[mu, x1, x2] real link angles; bc: boundary phases (+1 periodic, -1 antiperiodic) for fermion AND scalar
    Laplacian (the Laplacian is built from the same links, so f(-Delta) sees the same bc)."""
    V = L * L; idx = lambda a, b: (a % L) * L + (b % L)
    T = [np.zeros((V, V), complex) for _ in range(2)]
    for a in range(L):
        for b in range(L):
            i = idx(a, b)
            T[0][i, idx(a + 1, b)] = np.exp(1j * A[0, a, b]) * (bc[0] if a == L - 1 else 1)
            T[1][i, idx(a, b + 1)] = np.exp(1j * A[1, a, b]) * (bc[1] if b == L - 1 else 1)
    lap = sum(2 * np.eye(V) - t - t.conj().T for t in T)
    Dn = sum(np.kron((t - t.conj().T) / 2, gm) for t, gm in zip(T, gam))
    return lap, Dn, V
def fun(lap, h):
    ev, Q = np.linalg.eigh(lap); return (Q * h(ev)) @ Q.conj().T
def dist(L):
    x = np.arange(L * L) // L; y = np.arange(L * L) % L
    dx = np.abs(x[:, None] - x[None, :]); dx = np.minimum(dx, L - dx)
    dy = np.abs(y[:, None] - y[None, :]); dy = np.minimum(dy, L - dy)
    return dx + dy

# (d') non-perturbative R[U] for the gauged cut-out operator, 2D, antiperiodic bc (no p=0 mode)
fv = lambda l: 0.5 * l * step((l - l0) / (l1 - l0))
L = 32; dmat = dist(L); xs = np.arange(L)
print(f"(d') 2D L={L} antiperiodic, R[U] = 1/2 g5 D^-1 {{g5,D}} D^-1, cut (0.5,2); smooth background A_1 = eps cos(2 pi x2/L)")
prof = {}
for eps in (0.0, 0.02, 0.04):
    A = np.zeros((2, L, L)); A[0] = eps * np.cos(2 * np.pi * xs[None, :] / L) * np.ones((L, 1))
    lap, Dn, V = lattice(L, A, bc=(-1, -1))
    D = Dn + np.kron(fun(lap, fv), I2)
    Di = np.linalg.inv(D); G5f = np.kron(np.eye(V), G5)
    R = 0.5 * G5f @ Di @ (G5f @ D + D @ G5f) @ Di
    Rs = np.abs(R).reshape(V, 2, V, 2).max(axis=(1, 3))
    prof[eps] = (R, Rs)
R0m = prof[0.0][0]
for eps in (0.02, 0.04):
    dR = np.abs(prof[eps][0] - R0m).reshape(L*L, 2, L*L, 2).max(axis=(1, 3))
    line = " ".join(f"{dR[dmat == n].max():.1e}" for n in (2, 4, 8, 12, 16, 24, 32))
    print(f"   eps={eps}: max|R[U]-R[1]| at |x-y|_1 = 2,4,8,12,16,24,32: {line}")
line = " ".join(f"{prof[0.0][1][dmat == n].max():.1e}" for n in (2, 4, 8, 12, 16, 24, 32))
print(f"   free  : max|R[1]|        at |x-y|_1 = 2,4,8,12,16,24,32: {line}")

# ---------------- (e) Chiu-type D' in 2D ----------------
def background(L, Q, noise, rng):
    A = np.zeros((2, L, L)); x1 = np.arange(L)[:, None]; x2 = np.arange(L)[None, :]
    A[0] = -2 * np.pi * Q * x2 / L**2 * np.ones((L, 1))
    A[1][:, L - 1] = 2 * np.pi * Q * np.arange(L) / L
    return A + noise * rng.normal(size=A.shape)
rr = lambda l: 0.5 * step((l - 0.8) / (3.0 - 0.8))
print("(e) 2D U(1), periodic, Wilson r=1, overlap mass 1, R' = r(-Delta[U]), r=0 below 0.8, 1/2 above 3")
rng = np.random.default_rng(1)
for L, Q, noise in ((8, 0, 0.3), (8, 1, 0.0), (8, 2, 0.1), (12, -1, 0.15), (12, 3, 0.05)):
    A = background(L, Q, noise, rng)
    lap, Dn, V = lattice(L, A)
    Dw = Dn + 0.5 * np.kron(lap, I2)
    G5f = np.kron(np.eye(V), G5); Id = np.eye(2 * V)
    H = G5f @ (Dw - Id); ev, Qm = np.linalg.eigh(H)
    Dov = Id + G5f @ (Qm * np.sign(ev)) @ Qm.conj().T
    Rp = np.kron(fun(lap, rr), I2)
    Amat = Id + (Rp - 0.5 * Id) @ Dov
    Dp = Dov @ np.linalg.inv(Amat)
    gw = np.max(np.abs(G5f @ Dp + Dp @ G5f - 2 * Dp @ G5f @ Rp @ Dp))
    gh = np.max(np.abs(G5f @ Dp @ G5f - Dp.conj().T))
    sv = np.linalg.svd(Dp, compute_uv=False); nz = int(np.sum(sv < 1e-8))
    U_, S_, Vh = np.linalg.svd(Dp); null = Vh[S_ < 1e-8].conj().T
    chi = np.linalg.eigvalsh(null.conj().T @ G5f @ null) if nz else np.array([])
    npl, nmi = int(np.sum(chi > 0.5)), int(np.sum(chi < -0.5))
    idx = -np.trace(G5f @ Rp @ Dp).real
    idx_ov = -0.5 * np.trace(G5f @ Dov).real
    line = f"   L={L} Q={Q:+d} noise={noise}: GW {gw:.1e}, g5herm {gh:.1e}, s_min(A)={np.linalg.svd(Amat, compute_uv=False).min():.3f}, " \
           f"zero modes {nz} (n+={npl}, n-={nmi}), -Tr g5 R'D' = {idx:+.6f}, -Tr g5 Dov/2 = {idx_ov:+.6f}"
    if nz == 0:
        inv_dev = np.max(np.abs(np.linalg.inv(Dp) - (np.linalg.inv(Dov) + Rp - 0.5 * Id)))
        line += f", |D'^-1 - (Dov^-1 + R' - 1/2)| = {inv_dev:.1e}"
    print(line)
