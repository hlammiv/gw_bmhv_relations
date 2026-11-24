"""MC check of hatmom.pkl at integer m (n = m+3): random rotations of fixed x1, x2."""
import numpy as np, pickle, sympy as sp
out = pickle.load(open('hatmom.pkl', 'rb')); m = sp.Symbol('m')
rng = np.random.default_rng(1)
for M in (2, 4):
    n = M + 3
    x = rng.normal(size=(n, 2)); G = x.T @ x
    N = 400000
    Z = rng.normal(size=(N, n, n)); Qm, R = np.linalg.qr(Z)
    Y = np.einsum('nij,jk->nik', Qm, x)[:, :M, :]
    H = np.einsum('nia,nib->nab', Y, Y)
    for h in [(1, 1, 1), (2, 1, 0), (0, 3, 0), (2, 0, 2), (1, 2, 2), (3, 0, 2)]:
        if h not in out: continue
        mc = np.mean(H[:, 0, 0]**h[0] * H[:, 0, 1]**h[1] * H[:, 1, 1]**h[2])
        ex = sum(float(c.subs(m, M)) * G[0, 0]**g[0] * G[0, 1]**g[1] * G[1, 1]**g[2] for g, c in out[h].items())
        print(M, h, round(mc, 4), round(ex, 4), 'rel', round(abs(mc - ex) / abs(ex), 4))
