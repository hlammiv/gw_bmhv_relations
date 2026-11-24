"""Sparse version of tf2_common.Transverse (same conventions, same basis ordering kron(boson, fermion)); keeps
memory below ~1.5 GB at n = 3.  Checked against tf2_common at n = 1, 2 in b1 (DD, c_a, psi_a identical).

    a_a = (w x_a + d_a)/sqrt(2w),   DD = sqrt(2w)(psi^dag.a + psi.a^dag),   c_a = psi_a^dag - psi_a,
    E(khat) = exp(i khat.x) = exp(i kappa.(a+a^dag)) (x) 1_F,  kappa = khat/sqrt(2w).
"""
import itertools
import numpy as np
import scipy.sparse as sp
from scipy.linalg import expm


class SparseTransverse:
    def __init__(self, n, KB, w):
        self.n, self.KB, self.w = n, KB, w
        self.states = [s for s in itertools.product(range(KB + 1), repeat=n) if sum(s) <= KB]
        self.idx = {s: i for i, s in enumerate(self.states)}
        dB = self.dB = len(self.states); dF = self.dF = 2**n
        self.occ = np.array(self.states)
        self.NB = self.occ.sum(axis=1)
        self.aB = []
        for d in range(n):
            rows, cols, vals = [], [], []
            for j, s in enumerate(self.states):
                if s[d] > 0:
                    t = list(s); t[d] -= 1
                    rows.append(self.idx[tuple(t)]); cols.append(j); vals.append(np.sqrt(s[d]))
            self.aB.append(sp.csr_matrix((vals, (rows, cols)), shape=(dB, dB)))
        Zm = np.diag([1., -1.]); sm = np.array([[0., 1.], [0., 0.]]); I2 = np.eye(2)
        self.psF = []
        for d in range(n):
            m = np.array([[1.]])
            for j in range(n):
                m = np.kron(m, Zm if j < d else (sm if j == d else I2))
            self.psF.append(m)
        self.NF = np.round(np.diag(sum(p.T @ p for p in self.psF))).astype(int)
        IB, IF = sp.identity(dB, format='csr'), sp.identity(dF, format='csr')
        self.dim = dB * dF
        self.a = [sp.kron(A, IF, format='csr') for A in self.aB]
        self.psi = [sp.kron(IB, sp.csr_matrix(p), format='csr') for p in self.psF]
        self.c = [(p.T - p).tocsr() for p in self.psi]
        self.DD = (np.sqrt(2 * w) * sum(self.psi[d].T @ self.a[d] + self.psi[d] @ self.a[d].T for d in range(n))).tocsr()
        self.Ntot = np.kron(self.NB, np.ones(dF)) + np.kron(np.ones(dB), self.NF)
        self.Fdeg = np.kron(np.ones(dB, int), self.NF)
        self.ivac_F = int(np.where(self.NF == 0)[0][0])
        self.vac = np.zeros(self.dim); self.vac[self.idx[tuple([0] * n)] * dF + self.ivac_F] = 1.0

    def EB(self, khat):
        X = sum(khat[d] * (self.aB[d] + self.aB[d].T).toarray() / np.sqrt(2 * self.w) for d in range(self.n))
        return expm(1j * X)

    def applyB(self, MB, X):
        """apply MB (x) 1_F to X[..., dim]"""
        sh = X.shape
        Y = X.reshape(sh[:-1] + (self.dB, self.dF))
        return np.einsum('ij,...jf->...if', MB, Y).reshape(sh)

    def eigH(self):
        H = (self.DD @ self.DD).toarray()
        ev, U = np.linalg.eigh(H)
        del H
        return ev, U


class LevelTransverse:
    """Total-level truncation N_B + N_F <= L (revision after referee 4, D6).  DD conserves N_B + N_F, so on this space
    DD and DD^2 = 2w(N_B+N_F) are exact and there are no edge states; only E = exp(i khat.x) is truncated (Poisson tail).
    DD is assembled from its level-conserving hops directly (a product of separately truncated a, psi would leak).
    Operators are scipy.sparse on the full transverse space; basis states (boson occupations, fermion occupations)."""
    def __init__(self, n, L, w):
        self.n, self.L, self.w = n, L, w
        st = []
        for f in itertools.product([0, 1], repeat=n):
            for b in itertools.product(range(L + 1), repeat=n):
                if sum(b) + sum(f) <= L: st.append((b, f))
        self.states = st; self.idx = {s: i for i, s in enumerate(st)}; dim = self.dim = len(st)
        self.Ntot = np.array([sum(b) + sum(f) for b, f in st]); self.NB = np.array([sum(b) for b, f in st])
        self.Fdeg = np.array([sum(f) for b, f in st])
        def mk(fun):
            r, c, v = [], [], []
            for j, s in enumerate(st):
                res = fun(s)
                if res is None: continue
                key, amp = res
                if key in self.idx: r.append(self.idx[key]); c.append(j); v.append(amp)
            return sp.csr_matrix((np.array(v, float), (r, c)), shape=(dim, dim))
        def a_(d, dag):
            def f(s):
                b, fe = s; bb = list(b)
                if dag: bb[d] += 1; return (tuple(bb), fe), np.sqrt(bb[d])
                if b[d] == 0: return None
                bb[d] -= 1; return (tuple(bb), fe), np.sqrt(b[d])
            return mk(f)
        def p_(d, dag):
            def f(s):
                b, fe = s
                if fe[d] == (1 if dag else 0): return None
                ff = list(fe); ff[d] = 1 if dag else 0
                return (b, tuple(ff)), (-1.0)**sum(fe[:d])
            return mk(f)
        self.a = [a_(d, False) for d in range(n)]; self.ad = [a_(d, True) for d in range(n)]
        self.psi = [p_(d, False) for d in range(n)]; self.psid = [p_(d, True) for d in range(n)]
        self.c = [(self.psid[d] - self.psi[d]).tocsr() for d in range(n)]
        r, c, v = [], [], []
        for j, (b, fe) in enumerate(st):
            for d in range(n):
                sg = (-1.0)**sum(fe[:d])
                if fe[d] == 0 and b[d] > 0:
                    bb = list(b); bb[d] -= 1; ff = list(fe); ff[d] = 1
                    r.append(self.idx[(tuple(bb), tuple(ff))]); c.append(j); v.append(sg * np.sqrt(b[d]))
                if fe[d] == 1:
                    bb = list(b); bb[d] += 1; ff = list(fe); ff[d] = 0
                    r.append(self.idx[(tuple(bb), tuple(ff))]); c.append(j); v.append(sg * np.sqrt(b[d] + 1))
        self.DD = (np.sqrt(2 * w) * sp.csr_matrix((v, (r, c)), shape=(dim, dim))).tocsr()
        self.vac = np.zeros(dim); self.vac[self.idx[((0,) * n, (0,) * n)]] = 1.0

    def E(self, khat):
        X = sum(khat[d] * (self.a[d] + self.ad[d]) for d in range(self.n)) / np.sqrt(2 * self.w)
        return expm(1j * X.toarray())
