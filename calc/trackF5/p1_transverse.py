"""p1: three-insertion transverse supertraces against explicit truncated matrices (n = 1 and n = 2, three
non-collinear khat's in the plane).  Tests the closed forms of tf5_common (m0, P12, P13, P23), their n-independence
through the Gram matrix, the cyclic sign rule for a DD moved around the supertrace, and the transverse-vertex
identity used for the bulk Ward identity:
    Str[(-1)^F (khat_1.c E1) X1 h1 E2 X2 h2 E3 X3 h3]  with  khat.c E = -i[DD, E]
  = i ( chain[DD at 3, DD at p] + chain[DD at 1, DD at p] )   (one numerator DD at p; DD^2 = H when positions coincide;
    a DD standing before E1 equals minus a DD at position 3, because DD is odd and (-1)^F anticommutes with it).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tf5_common import Transverse, transverse_factors, dlogm0_dt, gram

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)

w = 0.8
cases = [(1, 80, np.array([[0.9], [-0.4], [0.3]]), (0.35, 0.5, 0.25)),
         (1, 80, np.array([[0.6], [0.5], [-1.1]]), (0.3, 0.45, 0.4)),       # Khat = 0 exactly (n = 1)
         (2, 20, np.array([[0.7, -0.5], [-0.2, 0.6], [0.4, 0.3]]), (0.8, 1.0, 0.7)),
         (2, 20, np.array([[0.7, -0.5], [-0.2, 0.6], [-0.5, -0.1]]), (0.9, 0.8, 1.0))]   # Khat = 0, n = 2
TR = {}
for n, Nb, kh, ts in cases:
    if n not in TR:
        TR.clear()
        TR[n] = Transverse(n, Nb, w)
    tr = TR[n]
    E = [tr.E(kh[i]) for i in range(3)]
    h = [tr.heat(t) for t in ts]
    D = tr.DD
    G = gram(kh)
    m0, P12, P13, P23 = transverse_factors(G, w, *[np.array(t) for t in ts])
    lab = f'n={n} Khat={np.round(kh.sum(0), 3)}'
    s0 = tr.str_(E[0] @ h[0] @ E[1] @ h[1] @ E[2] @ h[2])
    check(f'm0 {lab}', abs(s0 - m0) < 1e-9, f'{s0.real:.12f} vs {float(m0):.12f}')
    X = {(1, 2): E[0] @ D @ h[0] @ E[1] @ D @ h[1] @ E[2] @ h[2],
         (1, 3): E[0] @ D @ h[0] @ E[1] @ h[1] @ E[2] @ D @ h[2],
         (2, 3): E[0] @ h[0] @ E[1] @ D @ h[1] @ E[2] @ D @ h[2]}
    for pq, P in (((1, 2), P12), ((1, 3), P13), ((2, 3), P23)):
        sx = tr.str_(X[pq])
        check(f'DD pair {pq} {lab}', abs(sx - m0 * P) < 1e-9, f'{sx.real:.12f} vs {float(m0 * P):.12f}')
    # odd number of DD vanishes
    sx = tr.str_(E[0] @ D @ h[0] @ E[1] @ h[1] @ E[2] @ h[2])
    check(f'single DD vanishes {lab}', abs(sx) < 1e-10)
    # transverse vertex khat_1.c E1, with one numerator DD at p
    kc = sum(kh[0][a] * tr.c[a] for a in range(n))
    dl = dlogm0_dt(G, w, *[np.array(t) for t in ts])
    pair = {(1, 2): P12, (1, 3): P13, (2, 3): P23}
    def ch(a, b):
        if a == b:
            return -m0 * dl[a - 1]           # H at position a
        return m0 * pair[tuple(sorted((a, b)))]
    for p in (1, 2, 3):
        Xs = [np.eye(tr.dim), np.eye(tr.dim), np.eye(tr.dim)]
        Xs[p - 1] = D
        sx = tr.str_(kc @ E[0] @ Xs[0] @ h[0] @ E[1] @ Xs[1] @ h[1] @ E[2] @ Xs[2] @ h[2])
        pred = 1j * (ch(3, p) + ch(1, p))
        check(f'transverse vertex, numerator DD at {p}, {lab}', abs(sx - pred) < 1e-7, f'{sx:.10f} vs {complex(pred):.10f}')

# ---- transverse point splitting = transverse momentum (phase-space rotation a -> i a, psi -> i psi commutes with
# H, DD, (-1)^F): a vertex translated by delta, T(delta) = exp(-i delta.phat), acts like E(khat) with khat = w delta.
from scipy.linalg import expm
TR.clear()
tr = Transverse(1, 80, w)
Nbig = 200
ab = np.diag(np.sqrt(np.arange(1, Nbig)), 1)
def Tmat(delta):
    M = expm(delta * np.sqrt(w / 2) * (ab.T - ab))[:80, :80]
    return np.kron(M, np.eye(2))
for deltas, ts in (((0.9, -0.4, 0.3), (0.35, 0.5, 0.25)), ((0.6, 0.5, -1.1), (0.3, 0.45, 0.4))):
    Ts = [Tmat(d) for d in deltas]
    h = [tr.heat(t) for t in ts]
    D = tr.DD
    kh = w * np.array(deltas)[:, None]
    m0, P12, P13, P23 = transverse_factors(gram(kh), w, *[np.array(t) for t in ts])
    s0 = tr.str_(Ts[0] @ h[0] @ Ts[1] @ h[1] @ Ts[2] @ h[2])
    s12 = tr.str_(Ts[0] @ D @ h[0] @ Ts[1] @ D @ h[1] @ Ts[2] @ h[2])
    s23 = tr.str_(Ts[0] @ h[0] @ Ts[1] @ D @ h[1] @ Ts[2] @ D @ h[2])
    check(f'point splitting delta={deltas}: m0 and DD pairs equal those of khat = w delta',
          abs(s0 - m0) < 1e-9 and abs(s12 - m0 * P12) < 1e-9 and abs(s23 - m0 * P23) < 1e-9,
          f'{s0.real:.10f} vs {float(m0):.10f}; {s12.real:.10f} vs {float(m0*P12):.10f}')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
