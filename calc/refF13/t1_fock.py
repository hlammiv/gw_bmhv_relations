"""t1: boson kernel and full single-direction supertrace against explicit truncated Fock matrices (moderate T)."""
import sys, itertools
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, '.')
import rf13 as R
M = 120; w = 0.8
a = np.diag(np.sqrt(np.arange(1, M)), 1); ad = a.T.copy(); nb = np.diag(np.arange(M))
x = (a + ad) / np.sqrt(2 * w)
rng = np.random.default_rng(3)
worst = 0
for trial in range(6):
    N = 4 if trial % 2 else 3
    kh = rng.normal(size=N) * 0.8
    if trial >= 3:
        kh[-1] = -kh[:-1].sum()
    t = rng.uniform(0.15, 0.6, size=N)
    tau = 2 * w * t
    for ins in [(), ((1, 'a'), (2, 'd')), ((0, 'd'), (1, 'a')), ((0, 'a'), (0, 'd')) if False else ((0, 'a'), (2, 'd')), ((1, 'd'), (2, 'a'), (0, 'a'), (N - 1, 'd'))]:
        insd = {}
        for (i, k) in ins:
            insd.setdefault(i, []).append(k)
        if any(len(v) > 1 for v in insd.values()):
            continue
        Mop = np.eye(M, dtype=complex)
        ev = []
        for i in range(N):
            Mop = Mop @ expm(1j * kh[i] * x)
            ev.append((i, 'E', 1j * kh[i] / np.sqrt(2 * w)))
            for k in insd.get(i, []):
                Mop = Mop @ (a if k == 'a' else ad); ev.append((i, k, None))
            Mop = Mop @ np.diag(np.exp(-tau[i] * np.arange(M)))
        ref = np.trace(Mop)
        val = R.boson_factor(ev, [np.array([ti]) for ti in tau], Kzero=(trial >= 3))[0]
        worst = max(worst, abs(val - ref) / abs(ref))
print('boson factor vs Fock (M = 120): worst relative deviation %.1e' % worst)
assert worst < 1e-8
# full supersymmetric single direction: Str[(-1)^F prod c^{v} E DD^{S} e^{-tH}] vs Fock (boson x 2-state fermion)
f = np.array([[0, 0], [1, 0.]]); fd = f.copy(); fa = f.T.copy()          # fd = psi^dag |0> -> |1>
P = np.diag([1.0, -1.0])
psid = np.kron(np.eye(M), fd); psi = np.kron(np.eye(M), fa)
A = np.kron(a, np.eye(2)); Ad = np.kron(ad, np.eye(2))
DD = np.sqrt(2 * w) * (psid @ A + psi @ Ad); H = DD @ DD
c = psid - psi
X = np.kron(x, np.eye(2))
worst = 0
for trial in range(4):
    N = 4
    kh = rng.normal(size=N) * 0.7
    t = rng.uniform(0.2, 0.5, size=N)
    Hd = np.diag(H).real
    assert np.allclose(H, np.diag(Hd))
    for pol, S in [([None] * 4, {0, 1}), ([None] * 4, {0, 1, 2, 3}), ([0, None, None, None], {2}), ([0, None, 0, None], {1, 3}), ([None] * 4, {1, 3})]:
        Mop = np.eye(2 * M, dtype=complex)
        for i in range(N):
            if pol[i] is not None:
                Mop = Mop @ c
            Mop = Mop @ expm(1j * kh[i] * X)
            if i in S:
                Mop = Mop @ DD
            Mop = Mop @ np.diag(np.exp(-t[i] * Hd))
        ref = np.trace(np.kron(np.eye(M), P) @ Mop)
        val = R.transverse([np.array([ti]) for ti in t], kh[:, None], w, pol, set(S), [False])[0]
        worst = max(worst, abs(val - ref) / max(abs(ref), 1e-3))
        print(pol, S, val, ref)
print('full single-direction Str vs Fock: worst %.1e' % worst)
assert worst < 1e-7
