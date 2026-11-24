"""r1: normalization at khat = 0 (4D proper-time functional) with the referee code.
 (a) Bose-symmetric triangle: k_j . Gamma = C_j eps k k,  expected |C_j| = 1/12 pi^2 on every leg;
 (b) colour-ordered box WI defect Delta_j = k_j . A - contact_j, expected (1/48 pi^2) eps k_j on every leg (F6/F11);
 (c) pointwise / integrated checks: int dx C2 = 0 for the triangle 1/T coefficient (needed by the e^{-T} subtraction).
Usage: python3 r1_norm.py [n] [momentum set: W (worker's) | M (referee's)]"""
import sys, time
import numpy as np
sys.path.insert(0, '.')
import rf13 as R
n = int(sys.argv[1]) if len(sys.argv) > 1 else 8
mset = sys.argv[2] if len(sys.argv) > 2 else 'M'
w = 1.0
if mset == 'W':
    kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]])
else:
    kb = np.array([[-0.6, 0.25, 0.4, 0.15], [0.2, -0.7, 0.1, 0.45], [0.35, 0.3, -0.5, -0.2]])
kb = np.vstack([kb, -kb.sum(0)])
z = np.zeros((4, 1))
t0 = time.time()
# (a) triangle
k1, k2 = kb[0], kb[1]; k3 = -k1 - k2; KS = [k1, k2, k3]
ra = R.legs_r([k1, k2, k3]); rb = R.legs_r([k1, k3, k2])
G = R.amp(ra, np.zeros((3, 1)), w, n=2 * n) + np.transpose(R.amp(rb, np.zeros((3, 1)), w, n=2 * n), (0, 2, 1))
for j, (a, b) in zip(range(3), [(k2, k3), (k3, k1), (k1, k2)]):
    kG = np.tensordot(KS[j], G, axes=(0, j))
    if j == 1:
        kG = kG.T          # remaining indices (mu3, mu1) -> order (k3, k1) slots
    c, res = R.fit_eps(kG, [])  if False else (None, None)
    E = np.einsum('xyab,a,b->xy', R.EPS, a, b)
    cc = np.sum(kG * E) / np.sum(E * E)
    print(f'triangle leg {j+1}: k.Gamma = C eps k k, C * 12 pi^2 = {cc * 12 * np.pi**2:.6f}  (res {np.linalg.norm(kG - cc * E) / np.linalg.norm(kG):.1e})')
print(f'[{time.time()-t0:.0f}s]', flush=True)
# (b) box defect at khat = 0
t0 = time.time()
r0 = R.legs_r(kb)
A = R.amp(r0, z, w, n=n)
for j in range(4):
    r = np.roll(r0, -j, axis=0)
    Ar = np.transpose(A, list(np.roll(np.arange(4), -j)))
    k1v = r[-1] - r[0]
    kA = np.tensordot(k1v, Ar, axes=(0, 0))
    rA = np.vstack([r[1:-1], r[0]]); rB = r[1:]
    ct = -1j * (R.amp(rA, np.zeros((3, 1)), w, n=2 * n) - R.amp(rB, np.zeros((3, 1)), w, n=2 * n))
    D = kA - ct
    c, res = R.fit_eps(D, [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]])
    print(f'box leg {j+1}: 48 pi^2 (c1, c2, c3) = ({(c[0]*48*np.pi**2).real:+.6f}, {(c[1]*48*np.pi**2).real:+.1e}, {(c[2]*48*np.pi**2).real:+.1e}) res {res:.0e}; '
          f'|k.A|/|D| = {np.abs(kA).max()/np.abs(D).max():.2f}', flush=True)
print(f'[{time.time()-t0:.0f}s]')
