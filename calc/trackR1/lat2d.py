"""Shared 2D U(1) lattice tools for calc/trackR1 (sparse). Sites x = (x1, x2), index i = x1*L + x2, spin fastest.
Links U[mu, x1, x2] on (x, x+mu).  Backgrounds are built from prescribed plaquette angles theta(x) (exact on the torus).
"""
import numpy as np
import scipy.sparse as sps

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0]); I2 = np.eye(2)


def links_from_plaquettes(theta):
    """theta[x1,x2] (sum = 2 pi Q).  A1 = 0 except on column x1 = L-1; returns U and the measured plaquette angles."""
    L = theta.shape[0]
    A1 = np.zeros((L, L)); A2 = np.zeros((L, L))
    A2[1:, :] = np.cumsum(theta[:-1, :], axis=0)
    Th = theta.sum(axis=0)
    A1[L - 1, 1:] = -np.cumsum(Th[:-1])
    U = np.exp(1j * np.array([A1, A2]))
    P = U[0] * np.roll(U[1], -1, axis=0) * np.conj(np.roll(U[0], -1, axis=1)) * np.conj(U[1])
    return U, np.angle(P)


def periodic_gauss(L, c, w):
    x = np.arange(L)
    d1 = np.minimum(np.abs(x - c[0]), L - np.abs(x - c[0])); d2 = np.minimum(np.abs(x - c[1]), L - np.abs(x - c[1]))
    return np.exp(-(d1[:, None] ** 2 + d2[None, :] ** 2) / (2 * w * w))


def background(L, kind, Q=0, w=3.0, eps=0.3, c=None, rng=None):
    if c is None: c = (L // 2, L // 2)
    if kind == "free": th = np.zeros((L, L))
    elif kind == "uniform": th = np.full((L, L), 2 * np.pi * Q / L ** 2)
    elif kind == "bump":
        rho = periodic_gauss(L, c, w); th = 2 * np.pi * Q * rho / rho.sum()
    elif kind == "dipole":   # Q = 0: +eps*2pi flux at c, -eps*2pi at c + (L/4, 0)
        r1 = periodic_gauss(L, c, w); r2 = periodic_gauss(L, ((c[0] + L // 4) % L, c[1]), w)
        th = 2 * np.pi * eps * (r1 / r1.sum() - r2 / r2.sum())
    else: raise ValueError(kind)
    U, Pm = links_from_plaquettes(th)
    assert np.max(np.abs(np.angle(np.exp(1j * (Pm - th))))) < 1e-10
    if rng is not None:   # rough noise on top (does not change Q for small amplitude; Q measured by caller if needed)
        U = U * np.exp(1j * 0.3 * rng.normal(size=U.shape))
    return U, th


def shift(L, mu, U):
    """sparse site matrix T with (T f)(x) = U_mu(x) f(x+mu)."""
    V = L * L
    x1, x2 = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
    i = (x1 * L + x2).ravel()
    j = ((((x1 + (mu == 0)) % L) * L + (x2 + (mu == 1)) % L)).ravel()
    return sps.csr_matrix((U[mu].ravel(), (i, j)), shape=(V, V))


def wilson(U, r=1.0, m0=0.0):
    L = U.shape[1]; V = L * L; gs = [s1, s2]
    D = sps.kron(sps.identity(V), (2 * r + m0) * I2, format="csr")
    for mu in range(2):
        T = shift(L, mu, U)
        D = D - 0.5 * (sps.kron(T, r * I2 - gs[mu]) + sps.kron(T.conj().T, r * I2 + gs[mu]))
    return D.tocsr()


def naive_slash(U, gam):
    """D-slash = (1/2) sum_mu gam_mu (T_mu - T_mu^dag) with spin matrices gam (any size)."""
    L = U.shape[1]
    D = None
    for mu in range(2):
        T = shift(L, mu, U)
        t = 0.5 * sps.kron(T - T.conj().T, gam[mu])
        D = t if D is None else D + t
    return D.tocsr()


def laplacian(U):
    L = U.shape[1]; V = L * L
    Lp = 4 * sps.identity(V, format="csr")
    for mu in range(2):
        T = shift(L, mu, U); Lp = Lp - T - T.conj().T
    return Lp.tocsr()


def torus_dist(L, i0=0):
    x1, x2 = np.divmod(np.arange(L * L), L)
    a1, a2 = divmod(i0, L)
    d1 = np.minimum(np.abs(x1 - a1), L - np.abs(x1 - a1)); d2 = np.minimum(np.abs(x2 - a2), L - np.abs(x2 - a2))
    return d1, d2
