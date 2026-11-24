"""r0: the Mehler/JW transverse factors of rc.transverse against brute-force truncated Fock matrices
(own construction), d = 1 and d = 2 directions, N = 3, 4, all c / DD patterns up to the sizes used in the box."""
import itertools, sys
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, __import__('os').path.dirname(__file__))
import rc

def fock_ops(d, M, w):
    Mb = M + 40
    a_big = np.diag(np.sqrt(np.arange(1, Mb)), 1)
    a = a_big[:M, :M]
    xbig = (a_big + a_big.T) / np.sqrt(2 * w)
    jw = rc.JW(d)
    Ib = np.eye(M)
    def emb(op_b, b):                      # boson op in direction b, tensor fermion identity
        mats = [Ib] * d; mats[b] = op_b
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return np.kron(out, np.eye(jw.dim))
    def embf(op_f):
        return np.kron(np.eye(M**d), op_f)
    nb = np.arange(M)
    H = 0
    for b in range(d):
        H = H + emb(np.diag(2 * w * nb).astype(complex), b)
    H = H + embf(np.diag(2 * w * jw.pop).astype(complex))
    Hd = np.real(np.diag(H))
    DD = 0
    for b in range(d):
        DD = DD + np.sqrt(2 * w) * (embf(jw.cre[b]) @ emb(a, b) + embf(jw.ann[b]) @ emb(a.T, b))
    c = [embf(jw.cre[b] - jw.ann[b]) for b in range(d)]
    sg = np.real(np.diag(embf(np.diag(jw.sgnF))))
    def E(kh):
        out = None
        for b in range(d):
            Eb = expm(1j * kh[b] * xbig)[:M, :M]
            out = emb(Eb, b) if out is None else out @ emb(Eb, b)
        return out
    return Hd, DD, c, sg, E

def fock_str(t, kh, pol, S, w, M):
    N, d = kh.shape
    Hd, DD, c, sg, E = fock_ops(d, M, w)
    X = np.eye(len(Hd), dtype=complex)
    for i in range(N):
        if pol[i] is not None:
            X = X @ c[pol[i]]
        X = X @ E(kh[i])
        if i in S:
            X = X @ DD
        X = X * np.exp(-t[i] * Hd)[None, :]
    return np.sum(np.diag(X) * sg)

w = 1.3
worst = 0
rng = np.random.default_rng(1)
cases = []
for N in (3, 4):
    for d in (1, 2):
        kh = rng.normal(size=(N, d)) * 0.5
        if d == 2:
            kh[-1] = -kh[:-1].sum(0) * 0.6
        t = rng.uniform(0.25, 0.7, size=N)
        pols = [[None] * N]
        for i in range(N):
            for a in range(d):
                p = [None] * N; p[i] = a; pols.append(p)
        p = [None] * N; p[0] = 0; p[2] = d - 1; pols.append(p)
        for pol in pols:
            v = sum(q is not None for q in pol)
            for m in range(N + 1):
                if (m + v) % 2:
                    continue
                for S in itertools.combinations(range(N), m):
                    cases.append((N, d, kh, t, pol, set(S)))
print('cases', len(cases))
sel = rng.choice(len(cases), size=min(70, len(cases)), replace=False)
for idx in sorted(sel):
    N, d, kh, t, pol, S = cases[idx]
    M = 60 if d == 1 else 18
    ref = fock_str(t, kh, pol, S, w, M)
    ts = [np.array([ti]) for ti in t]
    val = rc.transverse(ts, kh, pol, S, w)[0]
    dev = abs(val - ref) / max(1, abs(ref))
    worst = max(worst, dev)
    print(f'N={N} d={d} pol={pol} S={sorted(S)}  mehler={val:.10f}  fock={ref:.10f}  dev={dev:.1e}')
print('MAX DEV', worst)
# Witten index / no-op check and extra orthogonal direction
for T in (1e-3, 0.1, 3.0):
    ts = [np.array([T / 3])] * 3
    print('no-op Str (should be 1):', rc.transverse(ts, np.zeros((3, 2)), [None] * 3, set(), w)[0])
