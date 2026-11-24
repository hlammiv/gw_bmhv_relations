"""Track K2 engine (independent of calc/trackK/kengine.py and calc/refK/).

Method
------
* 4D Dirac algebra: explicit 4x4 matrices (chiral rep, metric +---), two-line operators as
  16x16 Kronecker products; decomposition on the 10 chirality structures by exact linear solve.
* HV: explicit D0-dimensional Clifford algebra, D0 = 4 + n, built as
      gbar^mu = g4^mu (x) 1_h ,   ghat^a = g5_4 (x) (i e^a)   (e^a Euclidean Clifford, n even),
  so that {gbar, g5} = 0 and [ghat, g5] = 0 exactly (g5 = g5_4 (x) 1_h).  Operators and
  projectors are four-dimensional.  The four-dimensional part of a D0-dimensional structure is
  read off by the partial trace over the hat spaces (/h per line).  Single-hat structures drop
  out (tr e^a = 0); the two-hat structure sum_ab ghat^a ghat^b (x) ghat_a ghat_b keeps its
  identity component n: this is the tau = 1 convention.  Coefficients are fitted as polynomials
  in n from n = 0, 2, 4 (cross-line, degree 1) or n = 0, 2, 4 (same line, degree 2) and checked
  at a held-out n.
* NDR same-line: exact D0-dimensional algebra (gamma5-free strings, projector at the end).
* NDR cross-line: the Greek identities of 2208.10513 App. app:greek with all constants = 1
  (BMU) -- a prescription, i.e. an input.
* Colour: explicit SU(N) generators (N = 2, 3, 4) for the diagram colour rules.
"""
import itertools
from fractions import Fraction
import numpy as np

# ---------------------------------------------------------------- 4D gamma matrices (chiral rep)
I2 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
g4 = [np.block([[Z2, I2], [I2, Z2]])] + [np.block([[Z2, s], [-s, Z2]]) for s in (sx, sy, sz)]
g5_4 = 1j * g4[0] @ g4[1] @ g4[2] @ g4[3]
I4 = np.eye(4, dtype=complex)
PL4 = (I4 - g5_4) / 2
PR4 = (I4 + g5_4) / 2
eta4 = np.diag([1., -1., -1., -1.])


def sigma(g, m, n):
    return 0.5j * (g[m] @ g[n] - g[n] @ g[m])


def kron(a, b):
    return np.kron(a, b)


# ---------------------------------------------------------------- 4D basis of two-line structures
def basis4():
    """the ten Lorentz-invariant chirality structures, as 16x16 matrices"""
    P = {'L': PL4, 'R': PR4}
    B = {}
    for x, y in itertools.product('LR', repeat=2):
        B['S' + x + y] = kron(P[x], P[y])
        B['V' + x + y] = sum(eta4[m, m] * kron(g4[m] @ P[x], g4[m] @ P[y]) for m in range(4))
    for x in 'LR':
        B['T' + x + x] = sum(eta4[m, m] * eta4[n, n] * kron(sigma(g4, m, n) @ P[x], sigma(g4, m, n) @ P[x])
                             for m in range(4) for n in range(4))
    return B


B4 = basis4()
B4names = list(B4)
_Bmat = np.array([B4[k].ravel() for k in B4names]).T


def decompose4(M, tol=1e-9):
    c, res, rk, sv = np.linalg.lstsq(_Bmat, M.ravel(), rcond=None)
    r = np.linalg.norm(_Bmat @ c - M.ravel())
    assert r < 1e-8 * max(1, np.linalg.norm(M)), ('not in span', r)
    out = {}
    for k, v in zip(B4names, c):
        if abs(v) > tol:
            out[k] = v
    return out


def rat(x, den=2000):
    assert abs(x.imag) < 1e-8, x
    f = Fraction(x.real).limit_denominator(den)
    assert abs(float(f) - x.real) < 1e-8, (x, f)
    return f


# ---------------------------------------------------------------- D0-dimensional Clifford algebra
def euclid_clifford(n):
    """n even; returns n Hermitian matrices of size 2^(n/2) with {e_a, e_b} = 2 delta"""
    if n == 0:
        return [], 1
    e = [sx, sy]
    dim = 2
    while len(e) < n:
        # add two: e_a (x) sz, I (x) sx, I (x) sy
        new = [kron(a, sz) for a in e] + [kron(np.eye(dim), sx), kron(np.eye(dim), sy)]
        e = new
        dim *= 2
    return e[:n], dim


def gammas_D(n):
    """gamma^M, M = 0..3+n, with metric (+, -, ..., -); also 4D-embedded helper"""
    e, h = euclid_clifford(n)
    Ih = np.eye(h, dtype=complex)
    G = [kron(g, Ih) for g in g4] + [kron(g5_4, 1j * ea) for ea in e]
    eta = np.diag([1.] + [-1.] * (3 + n))
    emb = lambda X: kron(X, Ih)
    return G, eta, emb, h


def check_clifford(n):
    G, eta, emb, h = gammas_D(n)
    D = len(G)
    g5 = emb(g5_4)
    for a in range(D):
        for b in range(D):
            ac = G[a] @ G[b] + G[b] @ G[a]
            assert np.allclose(ac, 2 * eta[a, b] * np.eye(4 * h))
        if a < 4:
            assert np.allclose(G[a] @ g5 + g5 @ G[a], 0)
        else:
            assert np.allclose(G[a] @ g5 - g5 @ G[a], 0)
    return True


def ptrace_line(M, h):
    """single line: (4h x 4h) -> 4x4, normalized partial trace over the hat space"""
    T = M.reshape(4, h, 4, h)
    return np.einsum('aibi->ab', T) / h


def ptrace2(M, h):
    T = M.reshape(4, h, 4, h, 4, h, 4, h)
    # row index (a,i,b,j), col index (c,k,d,l); trace i=k, j=l
    R = np.einsum('aibjcidj->abcd', T)
    return R.reshape(16, 16) / h ** 2


# ---------------------------------------------------------------- operator Dirac structures
def gamma_struct(kind, chir, G, eta, emb):
    """list of (coef, Gamma_A, Gamma_B) with all indices contracted, 4D operator in D0 embedding.
    kind in V,S,T ; chir like 'LL','LR'.  Operator indices four-dimensional (HV)."""
    P = {'L': emb(PL4), 'R': emb(PR4)}
    out = []
    if kind == 'S':
        out.append((1.0, P[chir[0]], P[chir[1]]))
    elif kind == 'V':
        for m in range(4):
            out.append((eta[m, m], G[m] @ P[chir[0]], G[m] @ P[chir[1]]))
    elif kind == 'T':
        for m in range(4):
            for n_ in range(4):
                if m == n_:
                    continue
                out.append((eta[m, m] * eta[n_, n_], sigma(G, m, n_) @ P[chir[0]], sigma(G, m, n_) @ P[chir[1]]))
    return out


def diagram_structure(diag, kind, chir, n):
    """D0 = 4+n dimensional structure of a vertex diagram (HV: d-dim gluon vertex and loop
    gammas, 4D operator), partial-traced to 4D.  diag in a1, a2, b, bp, c1, c2.
    Returns 16x16 matrix."""
    G, eta, emb, h = gammas_D(n)
    D = len(G)
    ops = gamma_struct(kind, chir, G, eta, emb)
    tot = np.zeros((16, 16), dtype=complex)
    pt = lambda X: ptrace_line(X, h)
    for cf, A, Bm in ops:
        for al in range(D):
            for rho in range(D):
                w = cf * eta[al, al] * eta[rho, rho]
                ga, gr = G[al], G[rho]
                if diag == 'a1':
                    L1 = ga @ gr @ A @ gr @ ga; L2 = Bm
                elif diag == 'a2':
                    L1 = A; L2 = ga @ gr @ Bm @ gr @ ga
                elif diag == 'b':
                    L1 = ga @ gr @ A; L2 = ga @ gr @ Bm
                elif diag == 'bp':
                    L1 = A @ gr @ ga; L2 = Bm @ gr @ ga
                elif diag == 'c1':
                    L1 = ga @ gr @ A; L2 = Bm @ gr @ ga
                elif diag == 'c2':
                    L1 = A @ gr @ ga; L2 = ga @ gr @ Bm
                else:
                    raise ValueError(diag)
                # partial trace over the two hat spaces factorizes on a product
                tot += w * kron(pt(L1), pt(L2))
    return tot


def hv_coeffs(diag, kind, chir, ns=(0, 2, 4), hold=(6,)):
    """coefficients of the 4D-projected structure on the ten 4D basis elements as polynomials
    c0 + c1 n (+ c2 n^2); returns dict name -> (c0, c1, c2) as Fractions; held-out check."""
    data = {}
    for n in list(ns) + list(hold):
        data[n] = decompose4(diagram_structure(diag, kind, chir, n))
    names = sorted(set().union(*[set(d) for d in data.values()]))
    out = {}
    deg = 2 if diag in ('a1', 'a2') else 1
    for k in names:
        y = np.array([data[n].get(k, 0) for n in ns])
        V = np.vander(np.array(ns, float), deg + 1, increasing=True)
        cf = np.linalg.lstsq(V, y, rcond=None)[0]
        for hn in hold:
            pred = sum(cf[i] * hn ** i for i in range(deg + 1))
            assert abs(pred - data[hn].get(k, 0)) < 1e-7, (diag, kind, chir, k, pred, data[hn].get(k, 0))
        out[k] = tuple(rat(complex(c)) for c in cf) + ((Fraction(0),) if deg == 1 else ())
    return out


# ---------------------------------------------------------------- NDR
def ndr_sameline_factor(k, ns=(0, 2, 4, 6)):
    """gamma^al gamma^rho Gamma^(k) gamma_rho gamma_al = f(d) Gamma^(k), exact in D0 dims
    (gamma5-free; NDR moves the projector to the end).  Returns (c0, c1, c2) in n."""
    vals = []
    for n in ns:
        G, eta, emb, h = gammas_D(n)
        D = len(G)
        Gam = [np.eye(4 * h, dtype=complex), G[0], G[0] @ G[1]][k]
        tot = sum(eta[a, a] * eta[r, r] * G[a] @ G[r] @ Gam @ G[r] @ G[a] for a in range(D) for r in range(D))
        f = np.trace(np.linalg.pinv(Gam) @ tot) / (4 * h)
        assert np.allclose(tot, f * Gam)
        vals.append(f)
    V = np.vander(np.array(ns[:3], float), 3, increasing=True)
    cf = np.linalg.solve(V, np.array(vals[:3]))
    assert abs(sum(cf[i] * ns[3] ** i for i in range(3)) - vals[3]) < 1e-8
    return tuple(rat(complex(c)) for c in cf)


# Greek identities, 2208.10513 App. app:greek, all constants 1 (BMU).  Values in eps:
#   structure = sum_j (A_j + B_j eps) * basis_j ; here written as {basis: (A, B)} relative to the
#   chirality-structure basis (P_L normalization; identities are homogeneous in (1 +- g5)).
#   'same' = Gamma g_a g_b (x) Gamma g^a g^b ; 'rev' = Gamma g_a g_b (x) g^b g^a Gamma
GREEK = {
    ('V', 'LL'): {'same': {'VLL': (16, -4)}, 'rev': {'VLL': (4, -8)}},
    ('V', 'LR'): {'same': {'VLR': (4, 4)}, 'rev': {'VLR': (16, -16)}},
    # SLR: (1-+g5) g g (x) (1+-g5) g g = 4(1+eps); (1-+g5) g_n g_m (x) g^m g^n (1+-g5) = 4(1-2eps)
    ('S', 'LR'): {'same': {'SLR': (4, 4)}, 'rev': {'SLR': (4, -8)}},
    # SLL: same = (4-2eps) S - T ; rev = (4-2eps) S + T
    ('S', 'LL'): {'same': {'SLL': (4, -2), 'TLL': (-1, 0)}, 'rev': {'SLL': (4, -2), 'TLL': (1, 0)}},
    # TLL: same = -(48-80eps) S + (12-6eps) T ; rev = (48-80eps) S + (12-14eps) T
    ('T', 'LL'): {'same': {'SLL': (-48, 80), 'TLL': (12, -6)}, 'rev': {'SLL': (48, -80), 'TLL': (12, -14)}},
}

# eps = -n/2 ; NDR same-line exact factor (d-2k)^2 for rank k: k(V)=1, k(S)=0, k(T)=2
RANK = {'S': 0, 'V': 1, 'T': 2}


# ---------------------------------------------------------------- colour
def su_n_generators(N):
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
        m *= 1 / np.sqrt(2 * k * (k + 1))
        T.append(m)
    return T


def colour_rules(N):
    """colour tensor c[i,j,k,l] for (1bar_i 2_j)(3bar_k 4_l); returns, for O and Ot, the
    decomposition of each diagram's colour into (O, Ot)."""
    d = np.eye(N)
    O = np.einsum('ij,kl->ijkl', d, d)
    Ot = np.einsum('il,kj->ijkl', d, d)
    T = su_n_generators(N)
    legs = {'a1': (0, 1), 'a2': (2, 3), 'b': (0, 2), 'bp': (1, 3), 'c1': (0, 3), 'c2': (1, 2)}
    res = {}
    for name, c in (('O', O), ('Ot', Ot)):
        for dg, (p, q) in legs.items():
            new = np.zeros_like(c, dtype=complex)
            for t in T:
                # antiquark legs (0,2) act from the left (row), quark legs (1,3) from the right
                def act(x, leg):
                    if leg == 0:
                        return np.einsum('ai,ijkl->ajkl', t, x)
                    if leg == 1:
                        return np.einsum('ijkl,jb->ibkl', x, t)
                    if leg == 2:
                        return np.einsum('ak,ijkl->ijal', t, x)
                    if leg == 3:
                        return np.einsum('ijkl,lb->ijkb', x, t)
                new += act(act(c, p), q)
            A = np.array([O.ravel(), Ot.ravel()]).T
            co = np.linalg.lstsq(A, new.ravel(), rcond=None)[0]
            assert np.allclose(A @ co, new.ravel())
            res[(name, dg)] = co
    return res
