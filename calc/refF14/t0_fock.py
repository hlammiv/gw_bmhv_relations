"""t0: check rq.transverse (thermal Wick) against explicit truncated Fock matrices (d = 1, 2 directions, Jordan-Wigner
across directions), random t_i, khat_i (Khat != 0 and Khat = 0), all c / DD patterns of a 3- and 4-slot chain."""
import itertools, sys
import numpy as np
from scipy.linalg import expm
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rq

rng = np.random.default_rng(7)


def build(d, Nb, w):
    a1 = np.diag(np.sqrt(np.arange(1, Nb)), 1)
    I_b = np.eye(Nb); f = np.array([[0, 1], [0, 0]], float); P = np.diag([1.0, -1.0]); I2 = np.eye(2)

    def kron(lst):
        M = np.array([[1.0]])
        for m in lst:
            M = np.kron(M, m)
        return M
    A = []; PS = []
    for b in range(d):
        A.append(kron([a1 if c == b else I_b for c in range(d)] + [I2] * d))
        PS.append(kron([I_b] * d + [P] * b + [f] + [I2] * (d - b - 1)))
    Ftot = sum(p.T @ p for p in PS)
    H = 2 * w * sum(x.T @ x + p.T @ p for x, p in zip(A, PS))
    sgn = kron([I_b] * d + [P] * d)
    DD = sum(np.sqrt(2 * w) * (p.T @ x + p @ x.T) for x, p in zip(A, PS))
    X = [(x + x.T) / np.sqrt(2 * w) for x in A]
    return A, PS, H, sgn, DD, X


def brute(t, kh, w, pol, S, Nb):
    N, d = kh.shape
    A, PS, H, sgn, DD, X = build(d, Nb, w)
    Hd = np.diag(H)
    M = np.eye(len(H), dtype=complex)
    for i in range(N):
        if pol[i] is not None:
            M = M @ (PS[pol[i]].T - PS[pol[i]])
        M = M @ expm(1j * sum(kh[i, b] * X[b] for b in range(d)))
        if i in S:
            M = M @ DD
        M = M * np.exp(-t[i] * Hd)[None, :]
    return np.trace(sgn @ M)


worst = 0.0
CASES = [(1, 50, (3, 4), (0, 1, 2)), (2, 16, (3,), (0, 1, 2))] if os.environ.get('PART') != 'B' else [(2, 12, (4,), (1, 0))]
TOL = 1e-8 if os.environ.get('PART') != 'B' else 1e-7
for d, Nb, Ns, trials in CASES:
    for N in Ns:
        for trial in trials:
            w = rng.uniform(0.6, 1.5)
            t = rng.uniform(0.9, 1.6, N) / w
            kh = rng.uniform(-0.6, 0.6, (N, d))
            if trial == 1:
                kh[-1] = -kh[:-1].sum(0)          # Khat = 0
            if trial == 2:
                kh[1] = 0.0
            for npol in range(0, 3):
                for pslots in itertools.combinations(range(N), npol):
                    pol = [None] * N
                    for i in pslots:
                        pol[i] = int(rng.integers(d))
                    for m in range(N + 1):
                        if (m + npol) % 2:
                            continue
                        for S in itertools.combinations(range(N), m):
                            S = frozenset(S)
                            ar = rq.Arcs([np.array([2 * w * ti]) for ti in t])
                            K = kh.sum(0)
                            Kz = [abs(K[b]) < 1e-12 for b in range(d)]
                            if trial == 1:
                                kh[-1] = -kh[:-1].sum(0)
                            v = complex(np.atleast_1d(rq.transverse(ar, kh, w, pol, S, Kz))[0])
                            bf = brute(t, kh, w, pol, S, Nb)
                            err = abs(v - bf) / max(abs(bf), 1e-3)
                            worst = max(worst, err)
                            if err > TOL:
                                print('MISMATCH', d, N, trial, pol, sorted(S), v, bf, err)
            print(f'd={d} N={N} trial {trial}: worst rel. deviation so far {worst:.1e}', flush=True)
print('RESULT t0 worst', f'{worst:.2e}')
sys.exit(0 if worst < TOL else 1)
