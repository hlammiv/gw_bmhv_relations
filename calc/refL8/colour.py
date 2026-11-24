"""Referee refL8: explicit-matrix colour factors (SU(2) spins 1/2, 1, 3/2 and
SU(3) fundamental), fitted to S2*(alpha*C2 + beta*C_A).  Own code."""
import itertools
from fractions import Fraction
import numpy as np


def su2(j2):
    """spin j = j2/2 generators."""
    j = j2 / 2.0
    m = np.arange(j, -j - 1, -1)
    dim = len(m)
    Jp = np.zeros((dim, dim), complex)
    for i in range(1, dim):
        Jp[i - 1, i] = np.sqrt(j * (j + 1) - m[i] * (m[i] + 1))
    Jm = Jp.conj().T
    Jz = np.diag(m).astype(complex)
    return [(Jp + Jm) / 2, (Jp - Jm) / (2j), Jz]


def su3():
    l = np.zeros((8, 3, 3), complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    return [x / 2 for x in l]


def rep_data(T):
    NA = len(T)
    S2 = np.trace(T[0] @ T[0]).real
    f = np.zeros((NA, NA, NA))
    for a, b, c in itertools.product(range(NA), repeat=3):
        f[a, b, c] = (-1j * np.trace((T[a] @ T[b] - T[b] @ T[a]) @ T[c]) / S2).real
    CA = np.einsum('acd,bcd->ab', f, f)[0, 0]
    C2 = sum(T[a] @ T[a] for a in range(NA))[0, 0].real
    return dict(T=T, NA=NA, S2=S2, f=f, CA=CA, C2=C2, dim=T[0].shape[0])


REPS = [rep_data(su2(1)), rep_data(su2(2)), rep_data(su2(3)), rep_data(su3())]


def colour_value(seq, R, extlab):
    """seq: insertions (fermion-flow order).  Trace order is reversed.
    extlab: dict external name -> position in the external index tuple."""
    T = R['T']; NA = R['NA']; dim = R['dim']
    next_ = len(extlab)
    nI = sum(1 for it in seq if it[0] == 'I')
    tot = np.zeros((NA,) * next_, complex)
    for ext in itertools.product(range(NA), repeat=next_):
        acc = 0
        for e in (range(NA) if nI else [None]):
            M = np.eye(dim, dtype=complex)
            for it in reversed(seq):
                if it[0] == 'E':
                    M = M @ T[ext[extlab[it[1]]]]
                elif it[0] == 'EV':
                    M = M @ (R['C2'] * T[ext[extlab[it[1]]]])
                elif it[0] == 'I':
                    M = M @ T[e]
                elif it[0] == 'S':
                    M = M @ (R['C2'] * np.eye(dim))
            acc += np.trace(M)
        tot[ext] = acc
    if next_ == 2:
        return np.einsum('aa->', tot) / NA
    return np.einsum('abc,abc->', tot, R['f']) / (R['CA'] * NA)


def frac(x, maxden=64):
    return Fraction(x).limit_denominator(maxden)


def fit(seq, extlab):
    """return (alpha, beta) complex Fractions with value/S2 = alpha*C2 + beta*CA,
    plus max residual."""
    A = []; y = []
    for R in REPS:
        A.append([R['C2'], R['CA']]); y.append(colour_value(seq, R, extlab) / R['S2'])
    A = np.array(A); y = np.array(y)
    sol, *_ = np.linalg.lstsq(A.astype(complex), y, rcond=None)
    res = np.max(np.abs(A @ sol - y))
    al = complex(sol[0]); be = complex(sol[1])
    return (frac(al.real), frac(al.imag)), (frac(be.real), frac(be.imag)), res
