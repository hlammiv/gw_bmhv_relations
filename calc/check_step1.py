"""Numerical check of the free-fermion BMHV Ginsparg-Wilson identities (derivation/gw_bmhv.tex, Sec. 2).

BMHV algebra realized with integer extra dimensions: Euclidean Clifford algebra in 4+n dims,
gamma5 = g1 g2 g3 g4 (anticommutes with barred gammas, commutes with hatted gammas).
Checks, at random momenta p = (pbar, phat):
  (1) S = D^{-1}, D = i pslash, S = -i pslash/p^2
  (2) {g5, D} = D g5 R D  with  R = -2 i phatslash / p^2   (GW relation, evanescent R)
  (3) ghat5 = g5 (1 - R D) satisfies ghat5^2 = 1, ghat5^dag = ghat5
  (4) D ghat5 = - g5 D  (Luscher: D Phat_+- = P_-+ D)
  (5) S = S_chi + R/2 with {g5, S_chi} = 0
"""
import numpy as np

def clifford(n):
    """Hermitian gammas for Euclidean Cl(n), n even, via tensor products of Pauli matrices."""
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

rng = np.random.default_rng(1)
worst = 0.0
for nhat in (2, 4):
    g = clifford(4 + nhat); dim = g[0].shape[0]; one = np.eye(dim)
    g5 = g[0] @ g[1] @ g[2] @ g[3]
    for _ in range(200):
        p = rng.normal(size=4 + nhat); p2 = p @ p
        sl = lambda v, idx: sum(v[i] * g[i] for i in idx)
        pbar = sl(p, range(4)); phat = sl(p, range(4, 4 + nhat)); psl = pbar + phat
        D = 1j * psl; S = np.linalg.inv(D)
        R = -2j * phat / p2
        gh5 = g5 @ (one - R @ D)
        Schi = -1j * pbar / p2
        errs = [np.abs(S - (-1j * psl / p2)).max(),
                np.abs(g5 @ D + D @ g5 - D @ g5 @ R @ D).max(),
                np.abs(gh5 @ gh5 - one).max(), np.abs(gh5 - gh5.conj().T).max(),
                np.abs(D @ gh5 + g5 @ D).max(),
                np.abs(S - (Schi + R / 2)).max(), np.abs(g5 @ Schi + Schi @ g5).max(),
                np.abs(g5 @ R - R @ g5).max()]
        worst = max(worst, max(errs))
    # sanity: g5^2 = 1, anticommutes with barred, commutes with hatted
    assert np.allclose(g5 @ g5, one)
    assert all(np.allclose(g5 @ g[i] + g[i] @ g5, 0) for i in range(4))
    assert all(np.allclose(g5 @ g[i] - g[i] @ g5, 0) for i in range(4, 4 + nhat))
print(f"max deviation over all identities: {worst:.2e}")
assert worst < 1e-10
print("all step-1 identities hold")
