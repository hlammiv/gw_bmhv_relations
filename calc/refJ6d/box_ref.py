"""Referee J6d: independent W-N box (N = photon or Z), BMHV vs NDR, zero external momenta, massless fermions.

Method (independent of the worker's FORM realisation): explicit Dirac matrices of the irreducible
Clifford algebra in D = 4 + nh dimensions, nh = 0, 2, ..., 10 (Minkowski metric), BMHV gamma5 = i g0 g1 g2 g3
(anticommutes with gammabar, commutes with gammahat automatically).  Loop momentum: exact D-dimensional
symmetric integration  <k^{r1}...k^{r2n}> = (k^2)^n / [D(D+2)...(D+2n-2)] * sum over pairings of metrics.
The pairing sum S(nh) is a polynomial in nh; it is obtained by fitting the integer-nh values and checked on
an extra point.  Per-line traces normalised by 2^{(D-4)/2} (external states four-dimensional, i.e. the hat
space is traced line by line) and the projection onto gbar^lam P_X (x) gbar_lam P_Y is
tr1[M1 gbar_lam P_Xbar] tr2[M2 gbar^lam P_Ybar]/16.
NDR: all gammas D-dimensional, P_L appended at the right end of each line (anticommuting gamma5 moved there),
neutral coupling l_f only.  Output: coefficient polynomials, pickled, for box_int.py.
"""
import numpy as np, itertools, pickle, sys
from fractions import Fraction

def gammas(D):
    N = D // 2
    X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1]).astype(complex)
    I = np.eye(2, dtype=complex)
    es = []
    for j in range(N):
        for P in (X, Y):
            m = np.array([[1]], complex)
            for i in range(N):
                m = np.kron(m, Z if i < j else (P if i == j else I))
            es.append(m)
    g = [es[0]] + [1j * e for e in es[1:]]
    return g

def setup(D):
    G = gammas(D)
    dim = G[0].shape[0]
    one = np.eye(dim, dtype=complex)
    g5 = 1j * G[0] @ G[1] @ G[2] @ G[3]
    assert np.allclose(g5 @ g5, one)
    for m in range(D):
        a = g5 @ G[m] + G[m] @ g5 if m < 4 else g5 @ G[m] - G[m] @ g5
        assert np.allclose(a, 0)
    met = np.array([1.0] + [-1.0] * (D - 1))
    PL = (one - g5) / 2; PR = (one + g5) / 2
    return dict(G=G, one=one, PL=PL, PR=PR, met=met, D=D, dim=dim)

# factor kinds: ('W', slot), ('N', slot, f), ('S', sign)   (S always carries a k slot)
def factor_mats(env, kind, scheme, coup):
    """list over index values of matrices for this factor"""
    G, PL, PR, D = env['G'], env['PL'], env['PR'], env['D']
    out = []
    for m in range(D):
        if kind[0] == 'W':
            if scheme == 'B':
                out.append(G[m] @ PL if m < 4 else 0 * G[m])
            else:
                out.append(G[m])
        elif kind[0] == 'N':
            l, r, h = coup
            if scheme == 'B':
                out.append(G[m] @ (l * PL + r * PR) if m < 4 else h * G[m])
            else:
                out.append(l * G[m])
        elif kind[0] == 'S':
            out.append(kind[1] * G[m])
    return out

_CACHE = {}
def line_tensor(env, factors, scheme, coup, proj):
    key = (tuple(factors), scheme, coup, proj)
    if key not in _CACHE:
        _CACHE[key] = _line_tensor(env, factors, scheme, coup, proj)
    return _CACHE[key]

def _line_tensor(env, factors, scheme, coup, proj):
    """T[i1..ia, lam] = tr(prod factors (NDR: * P_L) gbar^lam P_projbar) / 2^{(D-4)/2}"""
    D = env['D']
    mats = [factor_mats(env, f, scheme, coup) for f in factors]
    tail = env['PL'] if scheme == 'N' else env['one']
    Pbar = env['PR'] if proj == 'L' else env['PL']
    norm = 2 ** ((D - 4) // 2)
    T = np.zeros((D,) * len(factors) + (4,), complex)
    for idx in itertools.product(range(D), repeat=len(factors)):
        M = mats[0][idx[0]]
        for a in range(1, len(factors)):
            M = M @ mats[a][idx[a]]
        M = M @ tail
        for lam in range(4):
            T[idx + (lam,)] = np.trace(M @ env['G'][lam] @ Pbar) / norm
    return T

def pairings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for i in range(1, len(lst)):
        rest = lst[1:i] + lst[i + 1:]
        for p in pairings(rest):
            yield [(a, lst[i])] + p

LET = 'abcdefghijklmnop'

def contract(env, T1, T2, labels1, labels2, kpairing, fixed):
    """labels: slot tags; fixed: list of (tag1, tag2) cross pairs (n, w), kpairing over k-slot tags"""
    met = env['met']
    pairs = list(fixed) + list(kpairing)
    letter = {}
    for i, (s, t) in enumerate(pairs):
        letter[s] = LET[i]; letter[t] = LET[i]
    sub1 = ''.join(letter[s] for s in labels1) + 'z'
    sub2 = ''.join(letter[s] for s in labels2) + 'z'
    metl = np.array([1, -1, -1, -1.0])
    ops = [T1, T2, metl] + [met] * len(pairs)
    subs = sub1 + ',' + sub2 + ',z,' + ','.join(LET[i] for i in range(len(pairs)))
    return np.einsum(subs + '->', *ops) / 16

# diagrams: (sign-carrying fermion props) line1 / line2 factor lists, N attached to f_i on line 1, f_j on line 2
def diagrams(wl, nl):
    """wl, nl: True for the longitudinal (k k) part of the W / N propagator"""
    Wv = ('W', 'k' if wl else 'w'); Nv = ('N', 'k' if nl else 'n')
    D = {}
    D['D13'] = ([Nv, ('S', -1), Wv], [Nv, ('S', +1), Wv], 1, 3)
    D['D23'] = ([Wv, ('S', +1), Nv], [Nv, ('S', +1), Wv], 2, 3)
    D['D14'] = ([Nv, ('S', -1), Wv], [Wv, ('S', -1), Nv], 1, 4)
    D['D24'] = ([Wv, ('S', +1), Nv], [Wv, ('S', -1), Nv], 2, 4)
    return D

def tags(factors, line):
    out = []; kc = 0
    for f in factors:
        if f[0] == 'S' or f[1] == 'k':
            out.append(f'k{line}{kc}'); kc += 1
        else:
            out.append(f[1] + str(line))
    return out

BASIS = {'l': (1, 0, 0), 'r': (0, 1, 0), 'h': (0, 0, 1)}

def run(nh):
    env = setup(4 + nh)
    res = {}
    for wl in (False, True):
        for nl in (False, True):
            for dname, (f1, f2, i, j) in diagrams(wl, nl).items():
                t1 = tags(f1, 1); t2 = tags(f2, 2)
                fixed = []
                if not nl: fixed.append(('n1', 'n2'))
                if not wl: fixed.append(('w1', 'w2'))
                ks = [t for t in t1 + t2 if t[0] == 'k']
                prs = list(pairings(ks))
                for sch in ('B', 'N'):
                    for px in ('L', 'R'):
                        for py in ('L', 'R'):
                            for c1, v1 in BASIS.items():
                                if sch == 'N' and c1 != 'l': continue
                                T1 = line_tensor(env, f1, sch, v1, px)
                                for c2, v2 in BASIS.items():
                                    if sch == 'N' and c2 != 'l': continue
                                    T2 = line_tensor(env, f2, sch, v2, py)
                                    S = sum(contract(env, T1, T2, t1, t2, p, fixed) for p in prs)
                                    res[(wl, nl, dname, sch, px + py, c1, c2)] = S
    return res

if __name__ == '__main__':
    nh = int(sys.argv[1])
    r = run(nh)
    pickle.dump(r, open(f'fw/box_nh{nh}.pkl', 'wb'))
    print('nh', nh, 'entries', len(r))
