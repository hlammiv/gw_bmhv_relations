"""q1: checks of the N = 3, 4 transverse factors (tf6_common.transverse, generated from the sympy derivation).
 (a) N = 3: agree with the closed forms of calc/trackF5/tf5_common.py (derived independently there)
 (b) N = 4: agree with explicit truncated Fock matrices (calc/trackF4/tf4_common.Transverse), n = 1 and n = 2
     (two transverse directions, oblique khat, Jordan-Wigner fermions), m0, all six DD pairs and the DD quartet,
     including a configuration with Khat = 0
 (c) N = 4 UV weight: log m0 / (-Khat^2/(4 w^2 T)) -> 1 as T -> 0 (only Khat enters); Khat = 0: m0 -> 1
 (d) N = 4 scaling region (T ~ khat^2/w^2 -> 0): P_pq -> Khat.(2 khat_(p,q] - Khat)/(4 w^2 T^2),
     P_1234 -> sum_pairings sgn (Khat.c_A)(Khat.c_B)/(16 w^4 T^4) - Khat.(k1 - k2 + k3 - k4)/(2 w^2 T^3),
     c_pq = 2 khat_(p,q] - Khat, khat_(p,q] = sum_{p<i<=q} khat_i
"""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, '..', 'trackF5')); sys.path.insert(0, os.path.join(here, '..', 'trackF4'))
import numpy as np
from tf6_common import transverse
from tf5_common import transverse_factors as tf5
from tf4_common import Transverse

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

rng = np.random.default_rng(7)
# (a)
worst = 0
for trial in range(30):
    w = rng.uniform(0.3, 2.0); d = rng.integers(1, 4)
    kh = rng.normal(size=(3, d)) * 0.8
    if trial % 5 == 0:
        kh[2] = -kh[0] - kh[1]
    t = list(rng.uniform(0.02, 2.0, size=3))
    m0, P = transverse(3, kh, w, [np.array(x) for x in t])
    G = kh @ kh.T
    a = tf5(G, w, *[np.array(x) for x in t])
    for x, y in ((m0, a[0]), (P[(1, 2)], a[1]), (P[(1, 3)], a[2]), (P[(2, 3)], a[3])):
        worst = max(worst, abs(x - y) / (abs(y) + 1e-3))
check('(a) N=3 Gram factors = trackF5 closed forms (30 random points, incl. Khat = 0)', worst < 1e-12, f'{worst:.1e}')

# (b) explicit matrices
def explicit(n, Nb, w, kh, t):
    Tr = Transverse(n, Nb, w)
    E = [Tr.E(kh[i]) for i in range(4)]
    h = [Tr.heat(t[i]) for i in range(4)]
    one = np.eye(Tr.dim)
    res = {}
    import itertools
    for size in (0, 2, 4):
        for S in itertools.combinations(range(1, 5), size):
            M = Tr.par.copy()
            for i in range(4):
                M = M @ E[i]
                if i + 1 in S:
                    M = M @ Tr.DD
                M = M @ h[i]
            res[S] = np.trace(M)
    m0 = res[()]
    return m0, {S: v / m0 for S, v in res.items() if S}

cases = [(1, 60, 0.8, np.array([[0.6], [-0.3], [0.5], [0.2]]), [0.3, 0.5, 0.2, 0.4]),
         (1, 60, 1.3, np.array([[0.4], [0.7], [-0.6], [-0.5]]), [0.15, 0.6, 0.35, 0.25]),   # Khat = 0
         (2, 22, 0.9, np.array([[0.5, 0.2], [-0.3, 0.4], [0.2, -0.5], [0.1, 0.3]]), [0.4, 0.3, 0.5, 0.35]),
         (2, 22, 1.1, np.array([[0.5, 0.25], [-0.25, 0.5], [0.0, -0.5], [-0.25, -0.25]]), [0.35, 0.45, 0.3, 0.5])]  # Khat = 0
for (n, Nb, w, kh, t) in cases:
    m0e, Pe = explicit(n, Nb, w, kh, t)
    m0, P = transverse(4, kh, w, [np.array(x) for x in t])
    dev = abs(m0 - m0e.real) / abs(m0)
    for S in Pe:
        dev = max(dev, abs(P[S] - Pe[S]) / (abs(Pe[S]) + 1e-2))
    imag = max(abs(m0e.imag), max(abs(v.imag) for v in Pe.values()))
    K = kh.sum(0)
    check(f'(b) N=4 explicit matrices n={n}, Nb={Nb}, |Khat|={np.linalg.norm(K):.2f}: m0, 6 pairs, quartet', dev < 1e-8,
          f'max rel dev {dev:.1e}, P1234 = {P[(1,2,3,4)]:.6f} vs {Pe[(1,2,3,4)].real:.6f}, imag {imag:.0e}')

# (c) UV weight
w = 0.7
kh = np.array([[0.5, 0.2, 0.0], [-0.3, 0.4, 0.1], [0.2, -0.1, 0.3], [0.1, 0.3, -0.2]])
K2 = (kh.sum(0)**2).sum()
x = np.array([0.1, 0.4, 0.2, 0.3])
vals = []
for T in (1e-2, 1e-3, 1e-4):
    lm0 = transverse(4, kh, w, [np.array(T * xi) for xi in x], return_log=True)
    vals.append(lm0 / (-K2 / (4 * w**2 * T)) - 1)
check('(c) N=4: log m0 / (-Khat^2/4w^2T) - 1 -> 0 (O(T))', abs(vals[2]) < 1e-3 and abs(vals[1] / vals[2]) > 8, str(np.round(vals, 7)))
kh0 = kh.copy(); kh0[3] = -kh0[:3].sum(0)
m0s = [transverse(4, kh0, w, [np.array(T * xi) for xi in x])[0] for T in (1e-2, 1e-3, 1e-4)]
check('(c) N=4, Khat = 0: m0 -> 1 as T -> 0 (not regulated)', abs(m0s[2] - 1) < 1e-4, str(np.round(np.array(m0s) - 1, 8)))

# (d) scaling region
def ksum(p, q, kh):
    return kh[p:q].sum(0)       # chain positions p < i <= q  (1-based p, q) -> python kh[p:q]
for s in (1e-2, 1e-3):
    khs = s * kh
    K = khs.sum(0)
    T = (K @ K) / (4 * w**2)
    m0, P = transverse(4, khs, w, [np.array(T * xi) for xi in x])
    dev = 0
    c = {}
    for (p, q) in [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]:
        c[(p, q)] = K @ (2 * ksum(p, q, khs) - K)
        pred = c[(p, q)] / (4 * w**2 * T**2)
        dev = max(dev, abs(P[(p, q)] / pred - 1))
    alt = K @ (khs[0] - khs[1] + khs[2] - khs[3])
    pred4 = (c[(1, 2)] * c[(3, 4)] - c[(1, 3)] * c[(2, 4)] + c[(1, 4)] * c[(2, 3)]) / (16 * w**4 * T**4) - alt / (2 * w**2 * T**3)
    dev4 = abs(P[(1, 2, 3, 4)] / pred4 - 1)
    print(f'   s = {s}: pairs max rel dev {dev:.2e}, quartet rel dev {dev4:.2e}')
check('(d) N=4 scaling forms of the six pairs and the quartet', dev < 5e-5 and dev4 < 5e-5)
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
