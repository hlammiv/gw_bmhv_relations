"""u0: validation of the numeric transverse evaluator (tf10_common.transverse_ratio, log_m0).
 (1) explicit truncated Fock matrices (calc/trackF4/tf4_common.Transverse, Jordan-Wigner), n = 1 and n = 2 (oblique
     khat's), N = 3 and N = 4, all assignments of up to two c_a vertices and DD insertions with even total fermion parity (random
     subsets of 70 and 60 for the 1296-dimensional n = 2, N = 4 cases, the latter with three and four c's)
     (including Khat = 0 configurations and all-transverse polarizations);
 (2) the stabilized Gram closed forms of calc/trackF6na/tf6_gram.py for even S without c's (N = 3, 4);
 (3) F4 closed form R_a = -2i khat_a S'(T)/khat^2 (one insertion) and the contracted identity
     khat.c E = -i [DD, E]  at the level of supertraces (N = 3, 4; note Str[(-1)^F DD E_1 Y] = -Str[(-1)^F E_1 Y DD]);
 (4) n-independence / Gram-only: the same Gram matrix embedded in d = 2 and d = 3 (rotated).
"""
import os, sys, itertools
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
sys.path.insert(0, os.path.join(here, '..', 'trackF4'))
import numpy as np
from tf10_common import Arcs, log_m0, transverse_ratio, F6
from tf4_common import Transverse, Sprime_closed

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

rng = np.random.default_rng(10)

_Ec = {}
def explicit(TR, kh, t, pol, S):
    M = None
    for i in range(len(t)):
        key = (id(TR), tuple(kh[i]), t[i])
        if key not in _Ec:
            _Ec[key] = (TR.E(kh[i]), np.exp(-t[i] * TR.Hdiag) * TR.keep)
        E, h = _Ec[key]
        X = E if pol[i] is None else TR.c[pol[i]] @ E
        if (i + 1) in S:
            X = X @ TR.DD
        X = X * h[None, :]
        M = X if M is None else M @ X
    return TR.str_(M)

def numeric(kh, w, t, pol, S):
    A = Arcs([np.array([x]) for x in t], w)
    P = transverse_ratio(np.asarray(kh, float), A, pol, S)
    return complex((np.exp(log_m0(np.asarray(kh, float), A)) * P)[0]) if not (isinstance(P, float) and P == 0.0) else 0.0

def all_cases(N, d, maxc=2):
    pos = range(1, N + 1)
    for nc in range(0, maxc + 1):
        for legs in itertools.combinations(range(N), nc):
            for dirs in itertools.product(range(d), repeat=nc):
                pol = [None] * N
                for l, a in zip(legs, dirs):
                    pol[l] = a
                for sS in range(nc % 2, N + 1, 2):
                    for S in itertools.combinations(pos, sS):
                        yield pol, S

# ---------------------------------------------------------------- (1) explicit matrices
w = 0.8
for (n, Nb) in ((1, 60), (2, 18)):
    TR = Transverse(n, Nb, w)
    for N in (3, 4):
        for label in ('generic', 'Khat=0'):
            kh = rng.normal(size=(N, n)) * 0.5
            if label == 'Khat=0':
                kh[-1] = -kh[:-1].sum(0)
            t = rng.uniform(0.45, 0.8, size=N)
            worst = 0; cnt = 0; nz = 0; scale = 0
            cases = list(all_cases(N, n))
            if n == 2 and N == 4:                      # 1296-dim matrices: random subset of 70 of the 264 assignments
                cases = [cases[i] for i in sorted(rng.choice(len(cases), 70, replace=False))]
            for pol, S in cases:
                a = explicit(TR, kh, t, pol, S)
                b = numeric(kh, w, t, pol, S)
                worst = max(worst, abs(a - b)); cnt += 1; nz += abs(a) > 1e-9; scale = max(scale, abs(a))
            check(f'(1) n = {n}, N = {N}, {label}: {cnt} (c, DD) assignments ({nz} non-zero) vs explicit Fock matrices',
                  worst < 2e-9 * max(scale, 1), f'max abs dev {worst:.1e} (max |value| {scale:.2f})')

# three and four c's (all-transverse polarizations), n = 2, N = 4
TR = Transverse(2, 18, w)
kh = rng.normal(size=(4, 2)) * 0.5; t = rng.uniform(0.45, 0.8, size=4)
worst = 0; cnt = 0; nz = 0; cases = []
for dirs in itertools.product(range(2), repeat=4):
    for nc in (3, 4):
        for legs in itertools.combinations(range(4), nc):
            pol = [None] * 4
            for l in legs:
                pol[l] = dirs[l]
            for sS in range(nc % 2, 5, 2):
                for S in itertools.combinations(range(1, 5), sS):
                    cases.append((pol, S))
for i in sorted(rng.choice(len(cases), 60, replace=False)):
    pol, S = cases[i]
    a = explicit(TR, kh, t, pol, S)
    worst = max(worst, abs(a - numeric(kh, w, t, pol, S))); cnt += 1; nz += abs(a) > 1e-9
check(f'(1) n = 2, N = 4, three and four c vertices: {cnt} random assignments ({nz} non-zero)', worst < 2e-9, f'max abs dev {worst:.1e}')

# ---------------------------------------------------------------- (2) tf6 Gram forms (even S, no c)
for N in (3, 4):
    kh = rng.normal(size=(N, 3)) * 0.7
    for label in ('generic', 'Khat=0'):
        if label == 'Khat=0':
            kh[-1] = -kh[:-1].sum(0)
        t = [rng.uniform(0.05, 1.5, size=40) for _ in range(N)]
        A = Arcs(t, w)
        m0, P = F6.transverse(N, kh, w, t)
        dev = np.abs(np.exp(log_m0(kh, A)) / m0 - 1).max()
        for S, val in P.items():
            mine = transverse_ratio(kh, A, [None] * N, S)
            dev = max(dev, np.abs(mine - val).max() / (np.abs(val).max() + 1e-300))
        check(f'(2) N = {N}, d = 3, {label}: m0 and all even-S ratios vs tf6_gram closed forms', dev < 1e-9, f'max rel dev {dev:.1e}')

# ---------------------------------------------------------------- (3) R_a closed form; contracted identity
kh1 = np.array([[0.7, -0.5]]); T = np.array([0.37, 1.0])
A = Arcs([T], w)
lam = (kh1 @ kh1.T)[0, 0] / (2 * w)
Sp = Sprime_closed(T, lam, w)
R = [np.exp(log_m0(kh1, A)) * transverse_ratio(kh1, A, [a], (1,)) for a in range(2)]
pred = [-2j * kh1[0, a] * Sp / (kh1 @ kh1.T)[0, 0] for a in range(2)]
check('(3) one insertion: Str[(-1)^F c_a E DD e^{-TH}] = -2i khat_a S\'/khat^2 (F4 eq. (R))',
      max(np.abs(R[a] - pred[a]).max() for a in range(2)) < 1e-13)
# khat_1.(c E_1) = -i (DD E_1 - E_1 DD): DD E_1 = DD attached to the previous propagator (slot N), E_1 DD = slot 1
for N in (3, 4):
    kh = rng.normal(size=(N, 2)) * 0.7
    t = [rng.uniform(0.05, 1.5, size=30) for _ in range(N)]
    A = Arcs(t, w)
    worst = 0
    for sS in (1, 3):
        for S in itertools.combinations(range(1, N + 1), sS):
            lhs = sum(kh[0, a] * transverse_ratio(kh, A, [a] + [None] * (N - 1), S) for a in range(2))
            # only S not containing slots 1, N (otherwise DD DD = H = -d/dt is needed)
            if 1 in S or N in S:
                continue
            S_after = tuple(sorted(S + (1,))); S_before = tuple(sorted(S + (N,)))
            # Str[(-1)^F DD E_1 Y] = -Str[(-1)^F E_1 Y DD]: the DD in front of E_1 moves to the end of slot N with a sign
            rhs = 1j * (transverse_ratio(kh, A, [None] * N, S_before) + transverse_ratio(kh, A, [None] * N, S_after))
            worst = max(worst, np.abs(lhs - rhs).max())
    check(f'(3) N = {N}: khat_1.Str[c E_1 Y] = -i Str[(DD E_1 - E_1 DD) Y] = i (P_[S+N] + P_[S+1]) m0, odd S without slots 1, N',
          worst < 1e-9, f'max abs dev {worst:.1e}')

# ---------------------------------------------------------------- (4) Gram-only / n-independence
N = 4
kh2 = rng.normal(size=(N, 2)) * 0.7
Rot, _ = np.linalg.qr(rng.normal(size=(3, 3)))
kh3 = np.hstack([kh2, np.zeros((N, 1))]) @ Rot.T
t = [rng.uniform(0.05, 1.5, size=30) for _ in range(N)]
A = Arcs(t, w)
worst = 0
for S in [(1,), (3,), (1, 2, 4), (2, 3, 4)]:
    # contracted with khat_2 on leg 1 (a rotation-invariant combination)
    a2 = sum(kh2[1, a] * transverse_ratio(kh2, A, [a, None, None, None], S) for a in range(2))
    a3 = sum(kh3[1, a] * transverse_ratio(kh3, A, [a, None, None, None], S) for a in range(3))
    worst = max(worst, np.abs(a2 - a3).max() / np.abs(a2).max())
for S in [(), (1, 3), (2, 4), (1, 2, 3, 4)]:
    a2 = sum(kh2[2, a] * kh2[3, b] * transverse_ratio(kh2, A, [a, b, None, None], S) for a in range(2) for b in range(2))
    a3 = sum(kh3[2, a] * kh3[3, b] * transverse_ratio(kh3, A, [a, b, None, None], S) for a in range(3) for b in range(3))
    a2 = a2 + sum(transverse_ratio(kh2, A, [a, a, None, None], S) for a in range(2)) * 0
    worst = max(worst, np.abs(a2 - a3).max() / np.abs(a2).max())
check('(4) c-vertex factors contracted with khat\'s: same in d = 2 and rotated d = 3 embedding (Gram-only)', worst < 1e-10, f'{worst:.1e}')
# trace over a of c_a c_a type (delta_ab contraction) DOES depend on n: delta_aa counts directions
S = ()
tr2 = sum(transverse_ratio(kh2, A, [a, a, None, None], S) for a in range(2))
tr3 = sum(transverse_ratio(kh3, A, [a, a, None, None], S) for a in range(3))
print(f'    (info) sum_a Str[c_a E_1 c_a E_2 ...]/m0 at one grid point: d = 2: {complex(np.ravel(tr2)[0]):.6f}, d = 3: {complex(np.ravel(tr3)[0]):.6f}'
      '  (differs: delta_aa counts the orthogonal directions, as W^cc in F7)')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
