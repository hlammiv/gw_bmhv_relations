"""Track F2 common tools (written independently of calc/trackF/tf_common.py).

Transverse Hilbert space at integer n:  (n oscillators, total boson number <= KB) x (n fermionic modes = forms).
    a_a = (w x_a + d_a)/sqrt(2w),   Q = sqrt(2w) psi^dag.a,   DD = Q + Q^dag = sqrt(2w)(psi^dag.a + psi.a^dag),
    DD^2 = 2w (N_B + N_F),   c_a = psi_a^dag - psi_a,   E(khat) = exp(i khat.x) = exp(i kappa.(a + a^dag)), kappa = khat/sqrt(2w).
Operators are stored as dense real/complex matrices on boson (x) fermion; ordering kron(boson, fermion).
The 4D spinor factor commutes with the transverse factor ("unconstrained notation" of trackF.tex Sec. 5.2):
    D(q) = i qslash (x) 1 + 1 (x) DD,   G(q) = (-i qslash + DD) (q^2 + DD^2)^(-1).
"""
import itertools
import numpy as np
from scipy.linalg import expm

def gammas():
    s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)
    Z = np.zeros((2, 2), complex)
    g = [np.block([[Z, -1j * s], [1j * s, Z]]) for s in (sx, sy, sz)] + [np.block([[Z, s0], [s0, Z]])]
    g5 = np.diag([1., 1., -1., -1.]).astype(complex)
    for a in range(4):
        for b in range(4):
            assert np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * (a == b) * np.eye(4))
        assert np.allclose(g[a] @ g5 + g5 @ g[a], 0)
    return g, g5

GAM, G5 = gammas()
PR = (np.eye(4) + G5) / 2
def sl(v):
    return sum(v[m] * GAM[m] for m in range(4))

class Transverse:
    def __init__(self, n, KB, w):
        self.n, self.KB, self.w = n, KB, w
        self.states = [s for s in itertools.product(range(KB + 1), repeat=n) if sum(s) <= KB]
        self.idx = {s: i for i, s in enumerate(self.states)}
        dB = self.dB = len(self.states); dF = self.dF = 2**n
        self.NB = np.array([sum(s) for s in self.states])
        # boson annihilators
        self.a = []
        for d in range(n):
            A = np.zeros((dB, dB))
            for j, s in enumerate(self.states):
                if s[d] > 0:
                    t = list(s); t[d] -= 1
                    A[self.idx[tuple(t)], j] = np.sqrt(s[d])
            self.a.append(A)
        # fermion annihilators (Jordan-Wigner), occupation basis; state index bit pattern
        Zm = np.diag([1., -1.]); sm = np.array([[0., 1.], [0., 0.]]); I2 = np.eye(2)
        self.psi = []
        for d in range(n):
            m = np.array([[1.]])
            for j in range(n):
                m = np.kron(m, Zm if j < d else (sm if j == d else I2))
            self.psi.append(m)
        self.NF = np.round(np.diag(sum(p.T @ p for p in self.psi))).astype(int)
        IB, IF = np.eye(dB), np.eye(dF)
        self.dim = dB * dF
        self.aT = [np.kron(A, IF) for A in self.a]              # a_a on full transverse space
        self.psT = [np.kron(IB, p) for p in self.psi]
        self.cT = [p.T - p for p in self.psT]
        self.DD = np.sqrt(2 * w) * sum(self.psT[d].T @ self.aT[d] + self.psT[d] @ self.aT[d].T for d in range(n))
        self.Ntot = np.kron(self.NB, np.ones(dF)) + np.kron(np.ones(dB), self.NF)   # level of each basis state
        self.vac = np.zeros(self.dim); self.vac[self.idx[tuple([0] * n)] * dF + int(np.where(self.NF == 0)[0][0])] = 1.0
        self.xT = [(A + A.T) / np.sqrt(2 * w) for A in self.aT]
    def E(self, khat):
        """exp(i khat.x) on the truncated space (accurate on states far below the cutoff)."""
        X = sum(khat[d] * (self.a[d] + self.a[d].T) / np.sqrt(2 * self.w) for d in range(self.n))
        return np.kron(expm(1j * X), np.eye(self.dF))
    def heat(self, t):
        """exp(-t * 2w * N_tot): uses DD^2 = 2w(N_B+N_F) (verified in a1 on states below the cutoff)."""
        return np.exp(-2 * self.w * t * self.Ntot)
    # singlet states (unnormalised):  B_j = (a^dag.a^dag)^j |0>,  F_j = (psi^dag.a^dag)(a^dag.a^dag)^(j-1) |0>
    def Bj(self, j):
        v = self.vac.copy(); R = sum(A.T @ A.T for A in self.aT)
        for _ in range(j): v = R @ v
        return v
    def Fj(self, j):
        v = self.Bj(j - 1)
        return sum(self.psT[d].T @ (self.aT[d].T @ v) for d in range(self.n))
