"""explicit SU(N) colour factors (fundamental fermions, S2 = 1/2), projected on f^{abc}"""
import numpy as np
from functools import lru_cache


@lru_cache(None)
def gens(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; T.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        T.append(m / np.sqrt(2 * k * (k + 1)))
    T = np.array(T)
    f = -2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T))
    assert np.allclose(f.imag, 0)
    return T, f.real


def coef(spec, N):
    T, f = gens(N)
    letters = {}
    def L(x):
        if x not in letters:
            letters[x] = 'abcdefghijklmnopqrstuvwxyz'[len(letters)]
        return letters[x]
    for x in ('a', 'b', 'c'):
        L(x)
    ops, terms, extra = [], [], 1.0
    for fac in spec:
        if fac[0] == 'f':
            ops.append(f); terms.append(''.join(L(x) for x in fac[1:]))
        elif fac[0] == 'T3':
            ops.append(np.einsum('aij,bjk,cki->abc', T, T, T)); terms.append(''.join(L(x) for x in fac[1:]))
        elif fac[0] == 'T2' and fac[1] == 'S':
            extra *= 0.5
        else:
            raise ValueError(fac)
    X = np.einsum(','.join(terms) + '->abc', *ops) * extra
    c = np.einsum('abc,abc->', X, f) / np.einsum('abc,abc->', f, f)
    # check X is proportional to f
    if not any(fac[0] == 'T3' for fac in spec):
        assert np.allclose(X, c * f, atol=1e-10), spec
    # (with a fermion triangle the remainder is a d^{abc} part, orthogonal to f; dropped by the f projection)
    return complex(c)
