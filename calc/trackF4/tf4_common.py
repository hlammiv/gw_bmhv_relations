"""Track F4: gamma5-odd sector of theory B, one loop, abelian.  Common building blocks (written from scratch).

Conventions (as trackF.tex Sec. 5, trackF_vertex.tex Sec. 1): Euclidean, hermitian gammas, unconstrained notation
D(q) = i qslash x 1 + 1 x DD, G(q) = (-i qslash + DD) int dt exp(-t(q^2 + DD^2)), constraint gamma5 (-1)^F = +1, so the
gamma5-odd part of a closed loop is (1/2) tr4[gamma5 ...] x Str_transverse[(-1)^F ...].
Transverse space (one direction): oscillator a, fermion psi (0-form / 1-form),
    DD = sqrt(2w) (psi^dag a + psi a^dag),  H = DD^2 = 2w (N_B + N_F),  c = psi^dag - psi,
    E(khat) = exp(i khat xhat),  xhat = (a + a^dag)/sqrt(2w).
Several directions: Jordan-Wigner tensor products (used only for explicit-matrix checks at n = 2).
"""
import numpy as np
from math import factorial
from scipy.special import eval_genlaguerre, roots_legendre

# ------------------------------------------------------------------------------------------------ 4D Dirac algebra
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
GAM = [np.kron(s1, s) for s in (s1, s2, s3)] + [np.kron(s2, I2)]          # hermitian, {g_mu, g_nu} = 2 delta
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
assert np.allclose(G5 @ G5, np.eye(4)) and all(np.allclose(G5 @ g + g @ G5, 0) for g in GAM)
for m in range(4):
    for n_ in range(4):
        assert np.allclose(GAM[m] @ GAM[n_] + GAM[n_] @ GAM[m], 2 * (m == n_) * np.eye(4))


def eps4():
    e = np.zeros((4, 4, 4, 4))
    import itertools
    for p in itertools.permutations(range(4)):
        sgn = np.linalg.det(np.eye(4)[list(p)])
        e[p] = sgn
    return e


EPS = eps4()
# trace tensors tr[g5 g_a g_b g_c g_d] and tr[g5 g_a ... g_f]
_G = np.array(GAM)
T4 = np.einsum('ij,ajk,bkl,clm,dmi->abcd', G5, _G, _G, _G, _G)
T6 = np.einsum('ij,ajk,bkl,clm,dmn,eno,foi->abcdef', G5, _G, _G, _G, _G, _G, _G)
assert np.allclose(T4, 4 * EPS)        # tr[g5 g_mu g_nu g_rho g_sigma] = 4 eps_{mu nu rho sigma}, eps_1234 = +1

# ------------------------------------------------------------------------------------------------ transverse, closed forms
def S_closed(T, lam, w):
    """Str[(-1)^F E(khat) e^{-T H}] = exp(-(khat^2/4w) coth(wT)),  lam = khat^2/(2w)."""
    return np.exp(-0.5 * lam / np.tanh(w * T))


def Sprime_closed(T, lam, w):
    """dS/dT."""
    with np.errstate(over='ignore'):
        sh = np.sinh(w * T)
        return S_closed(T, lam, w) * 0.5 * lam * w / sh**2


def c_weights(lam, Nmax):
    """level weights: S(T) = sum_N c_N exp(-2 w N T), c_N = e^{-lam/2} L_N^{(-1)}(lam)."""
    N = np.arange(Nmax + 1)
    # L_N^{(-1)}(x) = -(x/N) L_{N-1}^{(1)}(x) for N >= 1
    return np.exp(-lam / 2) * np.array([1.0] + [-(lam / k) * eval_genlaguerre(k - 1, 1, lam) for k in N[1:]])


# ------------------------------------------------------------------------------------------------ transverse, explicit matrices
def disp_matrix(kappa, Nb):
    """<m| exp(i kappa (a + a^dag)) |n>, exact matrix elements (truncated to m, n < Nb)."""
    M = np.zeros((Nb, Nb), complex)
    for m in range(Nb):
        for n_ in range(Nb):
            if m >= n_:
                d = m - n_
                M[m, n_] = np.exp(-kappa**2 / 2) * np.sqrt(factorial(n_) / factorial(m)) * (1j * kappa)**d \
                    * eval_genlaguerre(n_, d, kappa**2)
            else:
                d = n_ - m
                M[m, n_] = np.exp(-kappa**2 / 2) * np.sqrt(factorial(m) / factorial(n_)) * (1j * kappa)**d \
                    * eval_genlaguerre(m, d, kappa**2)
    return M


class Transverse:
    """n transverse directions (n = 1, 2), explicit matrices on (oscillators x forms), Jordan-Wigner fermions.
    Basis truncated to N_B < Nb per direction."""

    def __init__(self, n, Nb, w):
        self.n, self.Nb, self.w = n, Nb, w
        a = np.diag(np.sqrt(np.arange(1, Nb)), 1).astype(complex)
        Ib = np.eye(Nb, dtype=complex)
        f = np.array([[0, 1], [0, 0]], complex)        # psi: 1-form -> 0-form  (basis |0>=0-form, |1>=1-form)
        P = np.diag([1, -1]).astype(complex)             # (-1)^F for one direction
        If = np.eye(2, dtype=complex)
        self.a, self.psi = [], []
        for j in range(n):
            ops_b = [a if i == j else Ib for i in range(n)]
            ops_f = [f if i == j else (P if i < j else If) for i in range(n)]
            A = ops_b[0]
            for o in ops_b[1:]:
                A = np.kron(A, o)
            F = ops_f[0]
            for o in ops_f[1:]:
                F = np.kron(F, o)
            self.a.append(np.kron(A, np.eye(2**n)))
            self.psi.append(np.kron(np.eye(Nb**n), F))
        dim = Nb**n * 2**n
        self.dim = dim
        PF = P
        for _ in range(n - 1):
            PF = np.kron(PF, P)
        self.par = np.kron(np.eye(Nb**n), PF)            # (-1)^F
        self.DD = sum(np.sqrt(2 * w) * (self.psi[j].conj().T @ self.a[j] + self.psi[j] @ self.a[j].conj().T)
                      for j in range(n))
        self.c = [self.psi[j].conj().T - self.psi[j] for j in range(n)]
        # H = 2w (N_B + N_F), diagonal; use the exact diagonal (not DD^2, which is spoiled at the truncation edge)
        NB = sum(np.real(np.diag(self.a[j].conj().T @ self.a[j])) for j in range(n))
        NF = sum(np.real(np.diag(self.psi[j].conj().T @ self.psi[j])) for j in range(n))
        self.Hdiag = 2 * w * (NB + NF)
        # keep only states whose superpartner is inside the truncation: N_B + N_F <= Nb - 1 in every direction
        nbj = [np.real(np.diag(self.a[j].conj().T @ self.a[j])) for j in range(n)]
        nfj = [np.real(np.diag(self.psi[j].conj().T @ self.psi[j])) for j in range(n)]
        self.keep = np.all([nbj[j] + nfj[j] <= Nb - 1 for j in range(n)], axis=0).astype(float)

    def E(self, khat):
        """exp(i khat . xhat), product over directions of exact displacement matrices."""
        mats = [disp_matrix(khat[j] / np.sqrt(2 * self.w), self.Nb) for j in range(self.n)]
        M = mats[0]
        for o in mats[1:]:
            M = np.kron(M, o)
        return np.kron(M, np.eye(2**self.n))

    def heat(self, T):
        return np.diag(np.exp(-T * self.Hdiag) * self.keep)

    def str_(self, X):
        return np.trace(self.par @ X)


def simplex_rule(order):
    """Feynman-parameter rule on {x1+x2+x3=1}: split at centroid into 3 triangles, Duffy map with the singular
    point at each original vertex.  Returns nodes (N,3) and weights (sum = 1/2 = area in (x1,x2))."""
    g, wg = roots_legendre(order)
    g = 0.5 * (g + 1)
    wg = 0.5 * wg
    V = np.eye(3)
    C = np.ones(3) / 3
    nodes, wts = [], []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        # six triangles (V_i, M_ij, C), (V_i, C, M_ik): each contains exactly one original vertex, used as Duffy apex
        Mij, Mik = 0.5 * (V[i] + V[j]), 0.5 * (V[i] + V[k])
        for (B, Cc) in ((Mij, C), (C, Mik)):
            A = V[i]
            for u, wu in zip(g, wg):
                for v, wv in zip(g, wg):
                    # Duffy: point = A + u*(B - A) + u*v*(Cc - B)
                    p = A + u * (B - A) + u * v * (Cc - B)
                    # area of triangle (A,B,Cc) in (x1,x2) coords
                    ar = abs(np.linalg.det(np.array([[B[0] - A[0], Cc[0] - A[0]], [B[1] - A[1], Cc[1] - A[1]]])))
                    nodes.append(p)
                    wts.append(wu * wv * u * ar)
    return np.array(nodes), np.array(wts)
