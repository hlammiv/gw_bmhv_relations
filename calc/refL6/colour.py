"""refL6 colour: explicit SU(N) generators (generalised Gell-Mann, tr T^a T^b = delta/2), f^{abc} = -2i tr([T^a,T^b]T^c),
numerical tensor contraction (numpy einsum) for N = 2..6, exact rational fit to the Casimir basis."""
import numpy as np
import opt_einsum
from fractions import Fraction as Fr
import string

_cache = {}


def gens(N):
    if N in _cache:
        return _cache[N]
    T = []
    for j in range(N):
        for k in range(j + 1, N):
            m = np.zeros((N, N), complex)
            m[j, k] = m[k, j] = 0.5
            T.append(m)
            m = np.zeros((N, N), complex)
            m[j, k] = -0.5j
            m[k, j] = 0.5j
            T.append(m)
    for l in range(1, N):
        m = np.zeros((N, N), complex)
        for j in range(l):
            m[j, j] = 1
        m[l, l] = -l
        m *= 1 / np.sqrt(2 * l * (l + 1))
        T.append(m)
    T = np.array(T)
    f = -2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T))
    assert np.allclose(f.imag, 0)
    _cache[N] = (T, f.real.astype(complex))
    return _cache[N]


def value(chain, fs, mode, N):
    """chain: adjoint labels along the fermion line from the psibar end; fs: list of (a,b,c) f-triples; all labels
    summed except: mode 'V': external label 'X' (projected: c = sum_X tr(T^X M^X)/(C2 N)), 'S': c = tr M / N,
    'G': labels 'Xa','Xb' -> c = sum_a M^{aa}/(N^2-1)."""
    T, f = gens(N)
    A = N * N - 1
    letters = iter(string.ascii_letters)
    lab = {}

    def L(x):
        if x not in lab:
            lab[x] = next(letters)
        return lab[x]
    ops, subs = [], []
    if mode == 'G':
        lab['Xb'] = L('Xa')
    fund = [next(letters) for _ in range(len(chain) + (1 if mode == 'V' else 0) + 1)]
    seq = list(chain) + (['X'] if mode == 'V' else [])
    if seq:
        for n, a in enumerate(seq):
            ops.append(T)
            subs.append(L(a) + fund[n] + fund[n + 1])
        # close the trace
        subs[-1] = subs[-1][:2] + fund[0]
    for (a, b, c) in fs:
        ops.append(f)
        subs.append(L(a) + L(b) + L(c))
    if not ops:
        val = 1.0
        if mode == 'S':
            val = N
    else:
        val = opt_einsum.contract(','.join(subs) + '->', *ops)
    if mode == 'V':
        return val / ((N * N - 1) / 2)
    if mode == 'S':
        if not seq:
            return val / N * (N if ops == [] else N)
        return val / N
    return val / A


def basis(N, deg, mode):
    C2, CA = (N * N - 1) / (2 * N), N
    if mode == 'G':
        return [CA ** deg]
    return [C2 ** (deg - k) * CA ** k for k in range(deg + 1)]


def bnames(deg, mode):
    if mode == 'G':
        return ['CA^%d' % deg]
    return ['C2^%d*CA^%d' % (deg - k, k) for k in range(deg + 1)]


def fit(chain, fs, mode, deg):
    Ns = [2, 3, 4, 5, 6]
    y = np.array([value(chain, fs, mode, N) for N in Ns])
    M = np.array([basis(N, deg, mode) for N in Ns], float)
    out = []
    for part in (y.real, y.imag):
        c, *_ = np.linalg.lstsq(M, part, rcond=None)
        cr = [Fr(x).limit_denominator(2000) for x in c]
        res = M @ np.array([float(x) for x in cr]) - part
        assert np.max(np.abs(res)) < 1e-8, ('colour fit', chain, fs, mode, c, res)
        out.append(cr)
    return list(zip(out[0], out[1]))
