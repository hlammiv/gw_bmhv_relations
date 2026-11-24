"""SC6: explicit SU(N) colour (fundamental representation, N = 2..5), written from scratch.

Generators: generalised Gell-Mann matrices, normalised Tr[T^a T^b] = delta^{ab}/2 (S2 = 1/2, C2 = (N^2-1)/(2N),
C_A = N); f^{abc} = -2 i Tr([T^a,T^b] T^c).  A colour factor is a tensor network: a list of factors
  ('T', a, i, j)          generator matrix element (adjoint label a, fundamental row i, column j)
  ('f', a, b, c)          structure constant
  ('trR4', a, b, c, d)    Tr_R[T^a T^b T^c T^d] (used by BM's finite quartic counterterm)
contracted with numpy.einsum; external adjoint labels are projected with delta^{ab}/N_A (GG) or
f^{abc}/(C_A N_A) (GGG).  The result per N is fitted to S2 (alpha C2 + beta C_A) (or beta C_A for diagrams without
a fermion loop), and the fit is checked on the remaining N values.
"""
import itertools
from fractions import Fraction as Fr
import numpy as np

NS = (2, 3, 4, 5)


def generators(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; T.append(m)
    for l in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(l):
            m[i, i] = 1
        m[l, l] = -l
        m *= 1 / np.sqrt(2 * l * (l + 1))
        T.append(m)
    T = np.array(T)
    f = -2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T))
    assert np.max(np.abs(f.imag)) < 1e-12
    return T, f.real


_G = {}


def group(N):
    if N not in _G:
        T, f = generators(N)
        tr4 = np.einsum('aij,bjk,ckl,dli->abcd', T, T, T, T)
        _G[N] = dict(T=T, f=f, tr4=tr4, NA=N * N - 1, CA=N, C2=Fr(N * N - 1, 2 * N), S2=Fr(1, 2))
    return _G[N]


LETTERS = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def evaluate(factors, ext, N, mode):
    """factors: list of tuples with string labels; ext: list of external adjoint labels; mode 'GG' or 'GGG'"""
    g = group(N)
    labs = {}

    def L(x):
        if x not in labs:
            labs[x] = LETTERS[len(labs)]
        return labs[x]
    ops, subs = [], []
    for fc in factors:
        if fc[0] == 'T':
            ops.append(g['T']); subs.append(L(fc[1]) + L(fc[2]) + L(fc[3]))
        elif fc[0] == 'f':
            ops.append(g['f']); subs.append(L(fc[1]) + L(fc[2]) + L(fc[3]))
        elif fc[0] == 'trR4':
            ops.append(g['tr4']); subs.append(''.join(L(x) for x in fc[1:]))
        elif fc[0] == 'd':          # adjoint delta (two-point counterterm vertices)
            ops.append(np.eye(g['NA'])); subs.append(L(fc[1]) + L(fc[2]))
        else:
            raise ValueError(fc)
    if mode == 'GG':
        ops.append(np.eye(g['NA']) / g['NA']); subs.append(L(ext[0]) + L(ext[1]))
    else:
        ops.append(g['f'] / (g['CA'] * g['NA'])); subs.append(L(ext[0]) + L(ext[1]) + L(ext[2]))
    spec = ','.join(subs) + '->'
    return complex(np.einsum(spec, *ops, optimize=True))


def ratc(z, den=20000):
    re = Fr(z.real).limit_denominator(den)
    im = Fr(z.imag).limit_denominator(den)
    assert abs(float(re) - z.real) < 1e-9 and abs(float(im) - z.imag) < 1e-9, z
    return (re, im)


def fit(factors, ext, mode, fermion_loop=True):
    """returns ((alpha_re, alpha_im), (beta_re, beta_im)) with colour = S2 (alpha C2 + beta CA)
    (fermion_loop) or colour = beta CA (no fermion loop; alpha = 0).  Asserts the fit on all N."""
    vals = {N: evaluate(factors, ext, N, mode) for N in NS}
    if fermion_loop:
        # S2 = 1/2: v = (alpha C2 + beta N)/2; solve from N = 2, 3
        a2, a3 = float(group(2)['C2']), float(group(3)['C2'])
        M = np.array([[a2 / 2, 1.0], [a3 / 2, 1.5]])
        sol = np.linalg.solve(M, np.array([vals[2], vals[3]]))
        al, be = sol
        for N in NS:
            pred = (al * float(group(N)['C2']) + be * N) / 2
            assert abs(pred - vals[N]) < 1e-9, (factors, N, pred, vals[N])
        return ratc(al), ratc(be)
    be = vals[2] / 2
    for N in NS:
        assert abs(be * N - vals[N]) < 1e-9, (factors, N, be * N, vals[N])
    return (Fr(0), Fr(0)), ratc(be)


if __name__ == '__main__':
    for N in NS:
        g = group(N)
        T, f = g['T'], g['f']
        cas = np.einsum('aij,ajk->ik', T, T)
        print('N=%d: Tr TT = %s, Casimir = %s (C2 = %s), f f = %s (CA NA = %d)' % (
            N, np.round(np.einsum('aij,bji->ab', T, T)[0, 0].real, 12), np.round(cas[0, 0].real, 12), g['C2'],
            np.round(np.einsum('abc,abc->', f, f), 10), N * (N * N - 1)))
    # T^c T^a T^c = (C2 - CA/2) T^a
    print('Tr[T^a T^c T^b T^c] fit (S2(C2 - CA/2) expected):',
          fit([('T', 'a', 'i', 'j'), ('T', 'c', 'j', 'k'), ('T', 'b', 'k', 'l'), ('T', 'c', 'l', 'i')], ['a', 'b'], 'GG'))
    print('Tr[T^a T^b T^c] f-projection (i/2 S2 expected as beta=0, alpha... ):',
          [evaluate([('T', 'a', 'i', 'j'), ('T', 'b', 'j', 'k'), ('T', 'c', 'k', 'i')], ['a', 'b', 'c'], N, 'GGG') for N in NS])
