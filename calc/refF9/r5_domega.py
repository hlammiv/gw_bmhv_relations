"""refF9 r5 (referee): odd part of a Khat = 0 one-loop triangle with one delta-omega insertion.
The insertion is dM/domega with M = omega xhat (psi^dag + psi) (DD = M + i phat c), NOT a function of DD.  Since the
rest of the loop is a function g(DD) (all E = 1), the odd part is Str[(-1)^F X g(DD)]; only the level-diagonal part of
X (= DD/(2 omega)) contributes, and then levels pair off.  Check numerically for several g.  n = 1.
usage: python3 -I r5_domega.py
"""
import numpy as np
from scipy.linalg import expm

fails = []
w, NB = 0.9, 80
b = np.diag(np.sqrt(np.arange(1, NB)), 1)
f = np.array([[0., 1.], [0., 0.]])
A = np.kron(b, np.eye(2)); Psi = np.kron(np.eye(NB), f)
x = (A + A.T) / np.sqrt(2 * w)
pmom = 1j * np.sqrt(w / 2) * (A.T - A)
c = Psi.T - Psi
DD = np.sqrt(2 * w) * (Psi.T @ A + Psi @ A.T)
M = w * x @ (Psi.T + Psi)
print('DD = M + i p c :', np.abs(DD - (M + 1j * pmom @ c)).max())
F = np.diag([1., -1.] * NB)
X = x @ (Psi.T + Psi)          # dM/domega at fixed xhat
H = DD @ DD
low = np.diag(np.kron(np.arange(NB), np.ones(2))) < NB - 10
for name, g in (('e^{-tH}', expm(-0.7 * H)), ('DD e^{-tH}', DD @ expm(-0.7 * H)),
                ('DD^2 e^{-tH}', H @ expm(-0.5 * H)), ('(1+DD) e^{-tH}(2-DD)e^{-sH}',
                                                       (np.eye(2 * NB) + DD) @ expm(-0.4 * H) @ (2 * np.eye(2 * NB) - DD) @ expm(-0.3 * H))):
    val = np.trace(F @ X @ g)
    print(f'Str[(-1)^F X {name}] = {val:.2e}')
    if abs(val) > 1e-8:
        fails.append(name)
print('all passed' if not fails else f'FAILED {fails}')
raise SystemExit(1 if fails else 0)
