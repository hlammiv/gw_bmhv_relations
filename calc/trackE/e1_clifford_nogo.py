"""Track E, script 1: the algebraic no-go of dimensional regularization in integer dimension d=4+2k.

Realization (Euclidean, hermitian gammas):
    gbar^mu = gamma^mu (x) 1          (mu = 1..4)
    ghat^a  = gamma5   (x) Gam^a      (a = 1..2k),  Gam^a = Clifford generators of Cl(2k) ("taste" space)
    BMHV gamma5      = gamma5 (x) 1          (anticommutes with gbar, commutes with ghat)
    NDR  gamma5 = G  = gamma5 (x) Gam_chir   (anticommutes with ALL gammas),  Gam_chir = chirality of Cl(2k)

Checks
 (1) Clifford algebra and the two gamma5's have the stated (anti)commutators.
 (2) Uniqueness: the space of matrices anticommuting with all d gammas is one-dimensional (spanned by G).
 (3) tr(G g g g g) = 0 for k>=1, while tr(gamma5_BMHV gbar gbar gbar gbar) = 2^k * 4 * eps.
 (4) "tr T = - tr T" lemma: every taste matrix T with {T, phat.Gam} = 0 for all phat is traceless.
 (5) Cyclicity identity: d*t = (8-d)*t + [term with {gamma5, gamma^alpha}], verified for both gamma5's.
 (7) Limits of the reading: [D, 1 (x) Gam_chir] != 0; in the mass eigenbasis of tau = phat.Gam/|phat| the matrix Gam_chir is
     purely off-diagonal (the NDR gamma5 is a mode-changing vertex); tr(G g^1 ... g^d) = dim != 0.
 (6) One-loop AVV numerator with the NDR gamma5 vanishes identically (4D external momenta, d=6, 8),
     i.e. the two taste-chirality sectors cancel pointwise in the loop momentum (no phat averaging needed).
"""
import itertools
import numpy as np

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
I2 = np.eye(2, dtype=complex)

def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out

def clifford(n):
    """Hermitian generators of Cl(n), n even (n=0 -> [] acting on a 1-dim space)."""
    m = n // 2
    gs = []
    for j in range(m):
        for s in (sx, sy):
            gs.append(kron(*([sz] * j + [s] + [I2] * (m - j - 1))))
    return gs

def chir(gs, dim):
    if not gs:
        return np.eye(dim, dtype=complex)
    c = np.eye(dim, dtype=complex)
    for g in gs:
        c = c @ g
    n = len(gs)
    c = c * (1j) ** (n // 2) * (-1) ** (n // 2)   # phase so that c^2 = 1, hermitian (fixed below)
    # fix phase numerically
    ph = (c @ c)[0, 0]
    c = c / np.sqrt(ph)
    return c

def anticomm(a, b):
    return a @ b + b @ a

g4 = clifford(4); g5_4 = g4[0] @ g4[1] @ g4[2] @ g4[3]          # gamma5 = g1 g2 g3 g4, hermitian, squares to 1
assert np.allclose(g5_4 @ g5_4, np.eye(4))
eps4 = np.zeros((4, 4, 4, 4))
for perm in itertools.permutations(range(4)):
    eps4[perm] = np.linalg.det(np.eye(4)[list(perm)])

rng = np.random.default_rng(7)
for k in (0, 1, 2):
    nt = 2 ** k
    Gam = clifford(2 * k) if k else []
    Gch = chir(Gam, nt)
    gbar = [np.kron(g, np.eye(nt)) for g in g4]
    ghat = [np.kron(g5_4, G) for G in Gam]
    gam = gbar + ghat; d = len(gam); dim = 4 * nt; one = np.eye(dim)
    g5_bmhv = np.kron(g5_4, np.eye(nt)); G_ndr = np.kron(g5_4, Gch)
    # (1)
    for a in range(d):
        for b in range(d):
            assert np.allclose(anticomm(gam[a], gam[b]), 2 * (a == b) * one)
    assert all(np.allclose(anticomm(g5_bmhv, g), 0) for g in gbar)
    assert all(np.allclose(g5_bmhv @ g - g @ g5_bmhv, 0) for g in ghat)
    assert all(np.allclose(anticomm(G_ndr, g), 0) for g in gam)
    assert np.allclose(G_ndr @ G_ndr, one)
    # (2) null space of X -> ({X, gam_a})_a
    rows = []
    for g in gam:
        rows.append(np.kron(g, np.eye(dim)) + np.kron(np.eye(dim), g.T))   # vec(gX + Xg), row-major vec
    M = np.vstack(rows)
    sv = np.linalg.svd(M, compute_uv=False)
    nullity = int(np.sum(sv < 1e-9))
    assert nullity == 1, nullity
    # (3)
    t_ndr = np.zeros((4, 4, 4, 4), complex); t_bm = np.zeros((4, 4, 4, 4), complex)
    for idx in itertools.product(range(4), repeat=4):
        P = gbar[idx[0]] @ gbar[idx[1]] @ gbar[idx[2]] @ gbar[idx[3]]
        t_ndr[idx] = np.trace(G_ndr @ P); t_bm[idx] = np.trace(g5_bmhv @ P)
    assert np.allclose(t_bm, nt * 4 * eps4)
    if k >= 1:
        assert np.allclose(t_ndr, 0)
        # also with arbitrary (bar or hat) indices: all 4-gamma traces with G vanish
        for idx in itertools.product(range(d), repeat=4):
            assert abs(np.trace(G_ndr @ gam[idx[0]] @ gam[idx[1]] @ gam[idx[2]] @ gam[idx[3]])) < 1e-12
    # (4) taste matrices T with {T, Gam^a} = 0 for all a: one-dimensional, traceless
    if k >= 1:
        rowsT = [np.kron(G, np.eye(nt)) + np.kron(np.eye(nt), G.T) for G in Gam]
        u, s, vh = np.linalg.svd(np.vstack(rowsT))
        null = vh[np.abs(np.concatenate([s, np.zeros(vh.shape[0] - len(s))])) < 1e-9]
        assert null.shape[0] == 1
        T = null[0].reshape(nt, nt)
        assert abs(np.trace(T)) < 1e-12 and np.allclose(T / T[np.nonzero(np.abs(T) > 1e-9)][0], Gch / Gch[np.nonzero(np.abs(T) > 1e-9)][0])
    # (5) cyclicity identity for a gamma5-candidate X and P = product of four distinct gbar's:
    #   d t = sum_a tr(g_a P X g_a)  [cyclicity],  X g_a = -g_a X + {X, g_a},  sum_a g_a P g_a = (d-8) P
    #   =>  2 (d-4) t = sum_a tr(g_a P {X, g_a}).   X anticommuting  =>  (d-4) t = 0.
    for X in (g5_bmhv, G_ndr):
        for idx in [(0, 1, 2, 3), (1, 0, 2, 3), (3, 1, 0, 2)]:
            P = gbar[idx[0]] @ gbar[idx[1]] @ gbar[idx[2]] @ gbar[idx[3]]
            assert np.allclose(sum(g @ P @ g for g in gam), (d - 8) * P)
            t = np.trace(P @ X)
            rhs = sum(np.trace(g @ P @ anticomm(X, g)) for g in gam)
            assert abs(2 * (d - 4) * t - rhs) < 1e-10, (k, idx, 2 * (d - 4) * t, rhs)
    # (6) AVV numerator with NDR gamma5, 4D external momenta, generic d-dim loop momentum
    if k >= 1:
        worst = 0.0
        for _ in range(50):
            p = rng.normal(size=d); k1 = np.concatenate([rng.normal(size=4), np.zeros(d - 4)]); k2 = np.concatenate([rng.normal(size=4), np.zeros(d - 4)])
            sl = lambda v: sum(v[i] * gam[i] for i in range(d))
            S = lambda v: -1j * sl(v) / (v @ v)
            for lam, al, be in itertools.product(range(4), repeat=3):
                num = np.trace(gbar[lam] @ G_ndr @ S(p) @ gbar[al] @ S(p + k1) @ gbar[be] @ S(p - k2))
                worst = max(worst, abs(num))
        assert worst < 1e-10, worst
    # (7) limits of the "taste" reading (referee M1.1, M1.3)
    if k >= 1:
        ph = rng.normal(size=2 * k); mu = np.linalg.norm(ph)
        tau = sum(ph[a] * Gam[a] for a in range(2 * k)) / mu
        Dk = 1j * sum(rng.normal() * g for g in gbar) + 1j * np.kron(g5_4, mu * tau)
        X = np.kron(np.eye(4), Gch)
        assert np.linalg.norm(Dk @ X - X @ Dk) > 1e-3          # Gam_chir eigenspaces are NOT invariant under D
        w, U = np.linalg.eigh(tau)                              # mass eigenbasis (tau = +-1): the tower basis of e2
        Gt = U.conj().T @ Gch @ U; h = nt // 2
        assert np.linalg.norm(Gt[:h, :h]) < 1e-10 and np.linalg.norm(Gt[h:, h:]) < 1e-10   # purely off-diagonal
        full = G_ndr.copy()
        for g in gam: full = full @ g
        assert abs(abs(np.trace(full)) - dim) < 1e-9           # tr(G g^1...g^d) != 0: the model is not NDR at trace length d
    print(f"d = {d}: tastes = {nt}; unique anticommuting chirality = gamma5 (x) Gam_chir; "
          f"tr(G_NDR g^4) = {'0' if k else '4 eps (d=4: G = gamma5)'}; tr(gamma5_BMHV g^4) = {4*nt} eps; all checks passed")
print("e1: all assertions passed")
