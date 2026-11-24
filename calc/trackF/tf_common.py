"""Common tools for Track F (integer-n brute force in a Cartesian oscillator basis).

Everything is built from truncated ladder operators.  To avoid truncation artefacts
(spurious zero modes at the cutoff) an operator T is represented as a rectangular
matrix: columns = states with total boson number <= K, rows = states with total boson
number <= K+deg(T).  Then T^dag T is the exact compression of the true operator to the
column space (variational, no spurious modes).
"""
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def fock_basis(n, K):
    return [t for t in itertools.product(range(K + 1), repeat=n) if sum(t) <= K]

class Bosons:
    """n oscillators, total number <= KB, basis frequency b:  x=(a+a^dag)/sqrt(2b), d/dx=sqrt(b/2)(a-a^dag)."""
    def __init__(self, n, KB, b=1.0):
        self.n, self.KB, self.b = n, KB, b
        self.states = fock_basis(n, KB)
        self.index = {s: i for i, s in enumerate(self.states)}
        self.dim = len(self.states)
        self.N = np.array([sum(s) for s in self.states])
        self.a = []
        for d in range(n):
            rows, cols, vals = [], [], []
            for j, s in enumerate(self.states):
                if s[d] > 0:
                    t = list(s); t[d] -= 1
                    rows.append(self.index[tuple(t)]); cols.append(j); vals.append(np.sqrt(s[d]))
            self.a.append(sp.csr_matrix((vals, (rows, cols)), shape=(self.dim, self.dim)))
        self.x = [(A + A.T) / np.sqrt(2 * b) for A in self.a]
        self.d = [np.sqrt(b / 2) * (A - A.T) for A in self.a]
        self.r2 = sum(X @ X for X in self.x)
        self.id = sp.identity(self.dim, format='csr')

def fermions(n):
    """Jordan-Wigner psi_a (annihilation) on 2^n; returns (psi list, (-1)^F diagonal, N_F diagonal)."""
    Z = np.diag([1., -1.]); sm = np.array([[0., 1.], [0., 0.]]); I = np.eye(2)
    psi = []
    for a in range(n):
        m = np.array([[1.]])
        for j in range(n):
            m = np.kron(m, Z if j < a else (sm if j == a else I))
        psi.append(m)
    NF = sum(p.T @ p for p in psi) if n > 0 else np.zeros((1, 1))
    return psi, np.round(np.diag(NF)).astype(int)

def clifford(m):
    """Irreducible hermitian generators of Cl(m), dimension 2^{floor(m/2)}; returns (list, chirality or None)."""
    X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1.]).astype(complex)
    k = m // 2
    if k == 0:
        return ([np.array([[1.0 + 0j]])] if m == 1 else []), None
    gens = []
    for j in range(k):
        for P in (X, Y):
            mat = np.array([[1.0 + 0j]])
            for i in range(k):
                mat = np.kron(mat, Z if i < j else (P if i == j else np.eye(2)))
            gens.append(mat)
    chi = np.array([[1.0 + 0j]])
    for i in range(k):
        chi = np.kron(chi, Z)
    if m % 2 == 1:
        return gens + [chi], None
    return gens, chi

def low_spectrum(T, cols, k=40):
    """lowest k eigenvalues of T[:,cols]^dag T[:,cols] (dense)."""
    Tc = T.tocsc()[:, cols]
    H = (Tc.conj().T @ Tc)
    if H.shape[0] <= 3000 or k >= H.shape[0] - 2:
        return np.linalg.eigvalsh(H.toarray())[:k]
    w = spla.eigsh(H.tocsc(), k=k, sigma=-0.3, which='LM', return_eigenvectors=False)
    return np.sort(w)
