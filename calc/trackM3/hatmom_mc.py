"""Monte Carlo check of hatmom.moment for three vectors at degree 5, N = 7 (rank r = 4)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, sympy as sp, hatmom
rng = np.random.default_rng(1)
N = 7; r = N - 3
t = rng.normal(size=(3, N))
T = t @ t.T
mon = [(1, 2), (1, 3), (2, 3), (1, 1), (3, 3)]
ex = sum(c.subs(hatmom.Nsym, N)*np.prod([T[a-1, b-1] for a, b in k]) for k, c in hatmom.moment(mon).items())
S = 400000; acc = 0.0
for _ in range(S // 2000):
    Q, _r = np.linalg.qr(rng.normal(size=(2000, N, N)))
    P = Q[:, :, :r]
    h = np.einsum('ia,sak->sik', t, P)
    H = np.einsum('sik,sjk->sij', h, h)
    acc += np.sum(np.prod([H[:, a-1, b-1] for a, b in mon], axis=0))
print("exact %.6f   MC %.6f" % (float(ex), acc / S))
