"""a0 (Track F9): transverse factors of the longitudinal (xi) part against explicit truncated Fock matrices.

Vertex operators: O1 in {E, L1 = kh.c E(kh)}, O2 in {E^dag, L2 = -kh.c E(-kh)} (K_M V^M at the two photon ends,
transverse parts).  T_ij(a,b) = Str[(-1)^F O1 DD^a e^{-tA H} O2 DD^b e^{-tB H}].
Checks (n = 1, and n = 2 with Jordan-Wigner fermions, kh along direction 1):
  (i)   the operator identity [DD, E(kh)] = i kh.c E(kh) on the low block;
  (ii)  T_ij(a,b) for all a, b <= 3 against the table used by f9_common (W00, C00par and their t-derivatives):
        T_00 = W(a,b); T_10 = i[W(a,b+1)+W(a+1,b)]; T_01 = -i[W(a+1,b)-W(a,b+1)]; T_11 = -kh^2 C_par(a,b) (a, b even),
        all others zero.
usage: python3 -I a0_transverse_long.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
import f9_common as FC

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)


def build(n, NB, w):
    b = np.diag(np.sqrt(np.arange(1, NB)), 1)
    Ib, If = np.eye(NB), np.eye(2)
    f = np.array([[0., 1.], [0., 0.]]); Z = np.diag([1., -1.])

    def kl(ms):
        out = np.array([[1.]])
        for m in ms:
            out = np.kron(out, m)
        return out
    A, Psi = [], []
    for a in range(n):
        ob, of = [], []
        for c in range(n):
            ob += [b if c == a else Ib, If]
            of += [Ib, f if c == a else (Z if c < a else If)]
        A.append(kl(ob)); Psi.append(kl(of))
    DD = sum(np.sqrt(2 * w) * (P.T @ a + P @ a.T) for a, P in zip(A, Psi))
    NF = sum(P.T @ P for P in Psi)
    F = np.diag(1.0 - 2.0 * (np.round(np.diag(NF)).astype(int) % 2))
    Hex = 2 * w * (sum(a.T @ a for a in A) + NF)
    c = [P.T - P for P in Psi]
    X = [(a + a.T) / np.sqrt(2 * w) for a in A]
    return DD, F, Hex, c, X


def table(i, j, a, b, tA, tB, kh2, w):
    ti = FC.transverse_index('LL', (i, j, a, b, 0))
    if ti is None:
        return 0.0
    oa = -np.expm1(-2 * w * np.array([tA])); ob = -np.expm1(-2 * w * np.array([tB]))
    pre = {'-kh2': -kh2}.get(ti[0], ti[0])
    return pre * FC.wfun(ti[1], ti[2], ti[3], oa, ob, kh2 / (2 * w), w)[0]


w = 0.7
for n, NB, kap, TT in ((1, 90, 1.1, ((0.35, 0.8), (1.3, 0.4))), (2, 16, 0.9, ((0.9, 1.2),))):
    DD, F, Hex, c, X = build(n, NB, w)
    kh = np.array([kap] + [0.0] * (n - 1)); kh2 = kh @ kh
    E = expm(1j * sum(k * x for k, x in zip(kh, X))); Ed = E.conj().T
    kc = sum(k * cc for k, cc in zip(kh, c))
    low = np.diag(Hex) < 2 * w * (NB // 3)
    com = (DD @ E - E @ DD - 1j * kc @ E)[np.ix_(low, low)]
    check(f'n={n} (i) [DD,E] = i kh.c E on the low block', np.abs(com).max() < 1e-9, f'{np.abs(com).max():.1e}')
    O1 = [E, kc @ E]; O2 = [Ed, -kc @ Ed]
    for tA, tB in TT:
        hA = np.diag(np.exp(-tA * np.diag(Hex))); hB = np.diag(np.exp(-tB * np.diag(Hex)))
        worst = 0.0; nz = 0
        dA, dB = np.exp(-tA * np.diag(Hex)), np.exp(-tB * np.diag(Hex))
        pw = [np.linalg.matrix_power(DD, a) for a in range(4)]
        Pm = {(i, a): (F @ O1[i] @ pw[a]) * dA[None, :] for i in (0, 1) for a in range(4)}
        Qm = {(j, b): (O2[j] @ pw[b]) * dB[None, :] for j in (0, 1) for b in range(4)}
        for i in (0, 1):
            for j in (0, 1):
                for a in range(4):
                    for b in range(4):
                        if a + b > 5:
                            continue
                        val = np.sum(Pm[(i, a)] * Qm[(j, b)].T)
                        ref = table(i, j, a, b, tA, tB, kh2, w)
                        worst = max(worst, abs(val - ref)); nz += abs(ref) > 1e-12
        check(f'n={n} t=({tA},{tB}) (ii) T_ij(a,b), 56 entries ({nz} nonzero) vs table', worst < 1e-7, f'max dev {worst:.1e}')
print('\nall passed' if not fails else f'\nFAILED: {fails}')
raise SystemExit(1 if fails else 0)
