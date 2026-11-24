"""q4: the A^3 term of the simple-G anomaly of the rule (= proper-time 4D box + PT triangles, q3(3)) against the
Bardeen-Zumino consistent anomaly  delta Gamma = kappa int eps tr(alpha d(A dA - (i/2) A A A))  (D = d - iA).

Effective action Gamma = sum_N (-1)^{N+1}/N Tr[(G V)^N], V = -i Aslash:  Gamma_3 = (i/3) tr(TTT) AAA A_3,
Gamma_4 = -(1/4) tr(TTTT) AAAA A_4 (A_N = colour-ordered amplitudes of tf6_common).  Then
  delta Gamma |_{A^2 alpha} = - tr(T^a T^b T^c) alpha A A (k1.A_3),        k1.A_3 = (C/2) eps k2 k3 (per orientation)
  delta Gamma |_{A^3 alpha} = - i tr(T^a T^b T^c T^d) alpha A A A Delta(1234),
  Delta = k1.A_4 + i[A_3(2,3,4+1) - A_3(1+2,3,4)] = c eps^{nu rho sigma alpha} k1_alpha.
Matching the A^2 term gives kappa = -C/2; the BZ A^3 term (relative coefficient -i/2) then predicts c = C/(4i) = 1/(48 pi^2).
"""
import os, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from tf6_common import amplitude, box_r, EPS
fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)
rng = np.random.default_rng(11); k = rng.normal(size=(3, 4)) * 0.5; k = np.vstack([k, -k.sum(0)])
Z3 = np.zeros((3, 1)); Z4 = np.zeros((4, 1))
# triangle per orientation leg divergence
kt = k[:3].copy(); kt[2] = -kt[0] - kt[1]
A3 = amplitude(box_r(kt), Z3, 1.0, order=30)
E = np.einsum('xyab,a,b->xy', EPS, kt[1], kt[2])
Chalf = np.sum(np.einsum('m,mxy->xy', kt[0], A3) * E) / np.sum(E * E)
C = 2 * Chalf
check('triangle, one orientation: k1.A_3 = (C/2) eps k2 k3 with C = i/12pi^2', abs(C / (1j / (12 * np.pi**2)) - 1) < 1e-8, f'C/(i/12pi^2) = {C/(1j/(12*np.pi**2)):.9f}')
Tl = amplitude(box_r([k[1], k[2], k[3] + k[0]]), Z3, 1.0, order=30)
Tr = amplitude(box_r([k[0] + k[1], k[2], k[3]]), Z3, 1.0, order=30)
A4 = amplitude(box_r(k), Z4, 1.0, order=12)
D = np.einsum('m,mabc->abc', k[0], A4) + 1j * (Tl - Tr)
basis = [np.einsum('nrsa,a->nrs', EPS, k[i]) for i in range(3)]
M = np.array([b.ravel() for b in basis]).T
c, *_ = np.linalg.lstsq(M.astype(complex), D.ravel(), rcond=None)
res = np.linalg.norm(M @ c - D.ravel()) / np.linalg.norm(D)
pred = C / (4j)
check('box-level defect = c eps k1 with c = C/(4i) = 1/48pi^2 (Bardeen-Zumino A^3 coefficient)',
      abs(c[0] / pred - 1) < 1e-5 and np.abs(c[1:]).max() < 1e-5 * abs(c[0]) * 10 and res < 1e-5,
      f'c/pred = {c[0]/pred:.7f}, other components {np.abs(c[1:]).max()/abs(c[0]):.1e}, fit residual {res:.1e}')
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
