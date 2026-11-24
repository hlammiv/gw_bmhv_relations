"""Shared helpers for track B: explicit BMHV gamma algebra with integer n = d-4 extra dimensions.

Conventions (Euclidean): Hermitian gammas, {g_mu,g_nu}=2 delta, g5 = g1 g2 g3 g4 (Hermitian, g5^2=1),
{g5, gbar}=0, [g5, ghat]=0.  Traces are normalised to tr 1 = 4 (function tr4).
D = gamma.(d + i e A) -> i pslash + i e Aslash,  S(p) = -i pslash/p^2.
"""
import numpy as np

def clifford(n):
    sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
    I = np.eye(2, dtype=complex); m = n // 2; gs = []
    for k in range(m):
        for s in (sx, sy):
            ops = [sz] * k + [s] + [I] * (m - k - 1)
            g = ops[0]
            for o in ops[1:]:
                g = np.kron(g, o)
            gs.append(g)
    return gs

class Alg:
    def __init__(self, nhat):
        self.n = nhat; self.g = clifford(4 + nhat); self.dim = self.g[0].shape[0]
        self.one = np.eye(self.dim, dtype=complex)
        self.g5 = self.g[0] @ self.g[1] @ self.g[2] @ self.g[3]
    def bar(self, v):   # v: 4-vector
        return sum(v[i] * self.g[i] for i in range(4))
    def hat(self, v):   # v: n-vector
        return sum(v[i] * self.g[4 + i] for i in range(self.n))
    def sl(self, p):    # full (4+n)-vector
        return self.bar(p[:4]) + self.hat(p[4:])
    def S(self, p):
        return -1j * self.sl(p) / (p @ p)
    def tr4(self, M):
        return 4.0 * np.trace(M) / self.dim

def eps4(a, b, c, d):
    """epsilon_{mu nu rho sigma} a_mu b_nu c_rho d_sigma, eps_{1234}=+1."""
    return np.linalg.det(np.array([a, b, c, d], dtype=complex))
