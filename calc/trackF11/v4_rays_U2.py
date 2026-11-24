"""v4: ray limits of the odd box with TWO transversely polarized legs (v = 2), complement of v2 (v = 1).

A^{ab mu3 mu4} (legs 1, 2 transverse; adjacent) and A^{a mu2 b mu4} (legs 1, 3 transverse; opposite), rays khat_i = s v_i on
the two transverse legs, omega = 1, box order 6 (quadrature level ~1e-5 relative, F10 Table 1).
Tested: (i) the limit s -> 0 exists and equals the khat = 0 amplitude (no ray dependence, no local term);
(ii) it is proportional to delta^{ab} (off-diagonal parts vanish as s^2); (iii) the khat = 0 value does not depend
on the number of transverse directions of the embedding (d = 1, 2, 3); (iv) it is not a local eps k k polynomial.
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from tf11_common import tc, amp, box_r, check, finish, EPS

tc.TSUB = 4
ORDER = int(sys.argv[1]) if len(sys.argv) > 1 else 6
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
r0 = box_r(kb)
N_ = None
cases = [('adjacent (1,2)', (1, 2), np.array([[0.8, 0.3], [-0.2, 0.7], [0, 0], [0, 0]])),
         ('opposite (1,3)', (1, 3), np.array([[0.8, 0.3], [0, 0], [-0.2, 0.7], [0, 0]]))]


def polv(legs, a, b):
    p = [N_] * 4; p[legs[0] - 1] = a; p[legs[1] - 1] = b
    return p


for name, legs, v in cases:
    print(f'\n{name}:', flush=True)
    t0 = time.time()
    A0 = {d: amp(r0, np.zeros((4, d)), 1.0, pol=polv(legs, 0, 0), order=ORDER) for d in (1, 2, 3)}
    dd = max(np.abs(A0[d] - A0[1]).max() for d in (2, 3)) / np.abs(A0[1]).max()
    print(f'  khat = 0: |A^00| = {np.abs(A0[1]).max():.4e}; d = 2, 3 embeddings vs d = 1: {dd:.1e}  [{time.time()-t0:.0f}s]')
    check(f'{name}: khat = 0 value independent of the number of directions', dd < 1e-10, f'{dd:.1e}')
    E = lambda x, y: np.einsum('pqab,a,b->pq', EPS, x, y)
    B = np.array([E(kb[i], kb[j]).ravel() for i, j in [(0, 1), (0, 2), (1, 2)]]).T.astype(complex)
    c, *_ = np.linalg.lstsq(B, A0[1].ravel(), rcond=None)
    resl = np.linalg.norm(A0[1].ravel() - B @ c) / np.linalg.norm(A0[1])
    print(f'  best local eps k k fit leaves relative residual {resl:.2f}')
    check(f'{name}: khat = 0 value is not a local eps k k polynomial', resl > 0.1)
    devs = []; offs = []
    for s in (0.03, 0.01, 0.003):
        t0 = time.time()
        M = {(a, b): amp(r0, s * v, 1.0, pol=polv(legs, a, b), order=ORDER) for a in range(2) for b in range(2)}
        sc = np.abs(A0[1]).max()
        dev = max(np.abs(M[(0, 0)] - A0[1]).max(), np.abs(M[(1, 1)] - A0[1]).max()) / sc
        off = max(np.abs(M[(0, 1)]).max(), np.abs(M[(1, 0)]).max()) / sc
        devs.append(dev); offs.append(off)
        print(f'  s = {s:<5g}: |A^aa - A^00(khat=0)|/|A| = {dev:.1e},  |A^{{a!=b}}|/|A| = {off:.1e}  [{time.time()-t0:.0f}s]', flush=True)
    check(f'{name}: ray limit = khat = 0 value, proportional to delta^ab (deviations fall ~ s^2)',
          devs[-1] < 2e-4 and offs[-1] < 1e-4 and offs[-1] < offs[0] / 30,
          f'dev {devs[0]:.1e} -> {devs[-1]:.1e}, off-diagonal {offs[0]:.1e} -> {offs[-1]:.1e}')
finish()
