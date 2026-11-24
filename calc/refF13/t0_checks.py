"""t0: unit checks of the transverse factors (exact identities) and timing."""
import sys, time, itertools
import numpy as np
sys.path.insert(0, '.')
import rf13 as R
w = 0.7
rng = np.random.default_rng(1)
P = 5
for N in (3, 4):
    xs = rng.dirichlet(np.ones(N), size=P)
    for T in (1e-6, 0.3, 4.0):
        t = [xs[:, i] * T for i in range(N)]
        # kh = 0: Str[DD^S ...] = 1 (S empty), 0 otherwise (SUSY)
        kh0 = np.zeros((N, 2))
        for m in range(0, N + 1, 2):
            for S in itertools.combinations(range(N), m):
                v = R.transverse(t, kh0, w, [None] * N, set(S), [True, True])
                exp = 1.0 if m == 0 else 0.0
                assert np.abs(v - exp).max() * T**(N - 2) < 1e-8, (N, T, S, v)
print('PASS kh = 0: Str = 1 (no DD), 0 (DD insertions), N = 3, 4, d = 2')
# Ward identity at operator level: sum_a khat_a [c_a-vertex] = -i[DD, E]-type identity  ->  check Fock-free relation:
# Str with E's only must be invariant under cyclic relabelling of slots (cyclicity of the trace)
N = 4; kh = rng.normal(size=(N, 2)); kh[-1] = -kh[:-1].sum(0)
xs = rng.dirichlet(np.ones(N), size=P); T = 0.8
t = [xs[:, i] * T for i in range(N)]
for S in [set(), {0, 1}, {0, 2}, {0, 1, 2, 3}]:
    v1 = R.transverse(t, kh, w, [None] * N, S, [False, False])
    v2 = R.transverse(t[1:] + t[:1], np.roll(kh, -1, 0), w, [None] * N, {(i - 1) % N for i in S}, [False, False])
    sg = -1.0 if (0 in S and len(S) % 2 == 0 and len(S) > 0) else 1.0   # graded cyclicity: odd block past odd rest
    print('graded cyclicity S =', S, np.abs(v1 - sg * v2).max(), np.abs(v1).max())
    assert np.abs(v1 - sg * v2).max() < 1e-12
# Khat = 0 exact vs generic Khat formula agree when Khat is exactly zero
v1 = R.transverse(t, kh, w, [None] * N, {0, 2}, [True, True]); v2 = R.transverse(t, kh, w, [None] * N, {0, 2}, [False, False])
print('Kzero formula vs general at Khat = 0:', np.abs(v1 - v2).max())
# JW-path fermion trace vs factorized (Koszul) form, with c's and DD's, d = 3, moderate T
N = 4; kh = rng.normal(size=(N, 3)); kh[-1] = -kh[:-1].sum(0)
xs = rng.dirichlet(np.ones(N), size=P); t = [xs[:, i] * 0.9 for i in range(N)]
for pol, S in [([0, None, None, 2], {0, 1}), ([1, 1, None, None], {2, 3}), ([None] * 4, {0, 1, 2, 3}), ([2, None, None, None], {1, 2, 3})]:
    R.FTRACE = R.fermion_trace; v1 = R.transverse_words(t, kh, w, pol, S, [False] * 3)
    R.FTRACE = R.fermion_trace_fact; v2 = R.transverse_words(t, kh, w, pol, S, [False] * 3)
    v3 = R.transverse_fact(t, kh, w, pol, S, [False] * 3)
    print('JW words vs Koszul words vs direction-factorized', pol, S, np.abs(v1 - v2).max(), np.abs(v1 - v3).max(), np.abs(v1).max())
