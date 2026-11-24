"""Referee engine for track D (written from scratch; shares no code with calc/trackD).

Method (deliberately different from the author's):
  * BMHV algebra realised as  gbar^mu = g4^mu (x) 1,  ghat^a = g5_4 (x) Gam^a,  g5 = g5_4 (x) 1.
    The 4D factor is an explicit 4x4 matrix.  The extra-dimensional factor is NEVER represented by
    matrices: a string of Gam's with pairwise contracted indices is reduced SYMBOLICALLY in n = d-4
    using only {Gam^a,Gam^b} = 2 delta^ab and delta^a_a = n.  No interpolation in n anywhere.
  * One-loop integrals by Feynman parameters (not the G(a,b) master formula, not SO(d-1) averaging):
       1/(A^a B^b) = Gamma(a+b)/(Gamma(a)Gamma(b)) int_0^1 dx (1-x)^(a-1) x^(b-1) / [(1-x)A + xB]^(a+b),
       A = k^2, B = (k-p)^2, k = q + x p, Delta = x(1-x) p^2, p^2 = 1,
       int d^dq/pi^(d/2) (q^2)^j/(q^2+Delta)^s = Gamma(j+d/2)Gamma(s-j-d/2)/(Gamma(d/2)Gamma(s)) Delta^(j+d/2-s),
       q^{mu1}..q^{mu2j} -> (q^2)^j [sum over pairings of deltas] / (d(d+2)...(d+2j-2)).
  * External momentum p is 4-dimensional, p = |p| e_P with |p| = 1 (direction index PDIR).

Numerator strings are lists of tokens:
   numpy 4x4 matrix           explicit 4D matrix (gbar^mu, g5, pslash, ...)
   ('k',kind) ('l',kind)      kslash, lslash = kslash - pslash; kind 'f' (full), 'b' (bar part), 'h' (hat part)
   ('i',label,kind)           gamma with a summed Lorentz index `label` (must occur exactly twice)
"""
import itertools
from functools import lru_cache
import numpy as np
import sympy as sp

n, d, eps, xi = sp.symbols('n d epsilon xi')
PDIR = 3

# ---- 4D Euclidean gamma matrices (chiral representation), hermitian, {g_mu,g_nu} = 2 delta
s0 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1.0])
Z2 = np.zeros((2, 2), complex)
def _blk(a, b, c, e): return np.block([[a, b], [c, e]])
G4 = [_blk(Z2, -1j * s, 1j * s, Z2) for s in (sx, sy, sz)] + [_blk(Z2, s0, s0, Z2)]
ONE = np.eye(4, dtype=complex)
G5 = G4[0] @ G4[1] @ G4[2] @ G4[3]
for a in range(4):
    assert np.allclose(G5 @ G4[a] + G4[a] @ G5, 0)
    for b in range(4):
        assert np.allclose(G4[a] @ G4[b] + G4[b] @ G4[a], 2 * (a == b) * ONE)
assert np.allclose(G5 @ G5, ONE)
PS = G4[PDIR]


@lru_cache(maxsize=None)
def hatred(seq):
    """Reduce a product Gam^{a1} Gam^{a2} ... with every label occurring exactly twice to a polynomial in n."""
    if not seq:
        return sp.Integer(1)
    a = seq[0]
    j = seq.index(a, 1)
    if j == 1:
        return sp.expand(n * hatred(_canon(seq[2:])))
    b = seq[j - 1]
    swapped = seq[:j - 1] + (a, b) + seq[j + 1:]
    rest = list(seq[:j - 1] + seq[j + 1:])       # delta^{ab}: drop this b and this a, rename the other b -> a
    rest[rest.index(b)] = a
    return sp.expand(-hatred(_canon(swapped)) + 2 * hatred(_canon(tuple(rest))))


def _canon(seq):
    m = {}
    return tuple(m.setdefault(s, len(m)) for s in seq)


assert hatred((0, 0)) == n and sp.expand(hatred((0, 1, 0, 1)) - n * (2 - n)) == 0
assert sp.expand(hatred((0, 1, 1, 0)) - n * n) == 0 and sp.expand(hatred((0, 1, 2, 2, 1, 0)) - n**3) == 0


def _expand_momenta(tokens):
    """k = q + X p, l = q - Y p (X = x, Y = 1-x).  Returns list of (coef(X,Y), tokens with ('q',kind))."""
    X, Y = sp.symbols('X Y')
    out = [(sp.Integer(1), [])]
    for t in tokens:
        if isinstance(t, tuple) and t[0] in ('k', 'l'):
            kind = t[1]
            new = [(c, ts + [('q', kind)]) for c, ts in out]
            if kind != 'h':                       # p has no hat component
                f = X if t[0] == 'k' else -Y
                new += [(c * f, ts + [PS]) for c, ts in out]
            out = new
        else:
            out = [(c, ts + [t]) for c, ts in out]
    return out


def _pairings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for i in range(1, len(lst)):
        for p in _pairings(lst[1:i] + lst[i + 1:]):
            yield [(a, lst[i])] + p


def _contract(tokens, pairs, kinds, basis):
    """Sum over all index assignments of the contracted pairs; project on `basis` (4x4).  Returns poly in n."""
    opts = []
    for (i, j) in pairs:
        o = []
        if kinds[i] in 'fb' and kinds[j] in 'fb':
            o += list(range(4))
        if kinds[i] in 'fh' and kinds[j] in 'fh':
            o.append('h')
        opts.append(o)
    total = sp.Integer(0)
    nb = np.trace(basis.conj().T @ basis)
    for assign in itertools.product(*opts):
        slot = {}
        for pi, ((i, j), v) in enumerate(zip(pairs, assign)):
            slot[i] = (v, pi); slot[j] = (v, pi)
        M = ONE; hs = []
        for pos, t in enumerate(tokens):
            if pos in slot:
                v, pi = slot[pos]
                if v == 'h':
                    M = M @ G5; hs.append(pi)
                else:
                    M = M @ G4[v]
            else:
                M = M @ t
        c = np.trace(basis.conj().T @ M) / nb
        if abs(c) < 1e-12:
            continue
        assert abs(c.imag) < 1e-10, c
        cr = sp.nsimplify(round(c.real, 9), rational=True)
        total += cr * hatred(_canon(tuple(hs)))
    return sp.expand(total)


def integral(tokens, a, b, basis):
    """int d^dk/pi^(d/2)  [tokens] / ((k^2)^a ((k-p)^2)^b), projected on basis; exact in d (n = d-4)."""
    X, Y = sp.symbols('X Y')
    res = sp.Integer(0)
    acc = {}
    for coef, toks in _expand_momenta(tokens):
        qpos = [i for i, t in enumerate(toks) if isinstance(t, tuple) and t[0] == 'q']
        if len(qpos) % 2:
            continue
        labels = {}
        kinds = {}
        for i, t in enumerate(toks):
            if isinstance(t, tuple):
                if t[0] == 'q':
                    kinds[i] = t[1]
                else:
                    labels.setdefault(t[1], []).append(i); kinds[i] = t[2]
        fixed = []
        for lab, pos in labels.items():
            assert len(pos) == 2, lab
            fixed.append(tuple(pos))
        j = len(qpos) // 2
        s = sp.Integer(0)
        for pr in _pairings(qpos):
            s += _contract(toks, fixed + pr, kinds, basis)
        if s == 0:
            continue
        acc[j] = acc.get(j, 0) + coef * s
    for j, num in acc.items():
        num = sp.Poly(sp.expand(num.subs(n, d - 4)), X, Y)
        norm = sp.prod([d + 2 * i for i in range(j)])
        s_ = a + b
        rad = sp.gamma(j + d / 2) * sp.gamma(s_ - j - d / 2) / (sp.gamma(d / 2) * sp.gamma(s_))
        pref = sp.gamma(a + b) / (sp.gamma(a) * sp.gamma(b))
        e = j + d / 2 - s_
        for (u, v), c in num.terms():
            A = b - 1 + u + e; B = a - 1 + v + e          # int x^A (1-x)^B
            beta = sp.gamma(A + 1) * sp.gamma(B + 1) / sp.gamma(A + B + 2)
            res += c / norm * rad * pref * beta
    return res


def ser(expr, order=1):
    e = sp.gammasimp(expr.subs(d, 4 - 2 * eps))
    return sp.expand(sp.series(e, eps, 0, order).removeO())


def vertex(inner, basis, feyn=None, gauge=True):
    """One-loop vertex integral  int [ g^al INNER g_al/(K^2 L) - (1-xi) lslash INNER lslash/(K^2 L^2) ].
    `feyn(alpha_token_left, alpha_token_right)` may override the Feynman-gauge string."""
    I1 = integral([('i', 'al', 'f')] + inner + [('i', 'al', 'f')], 2, 1, basis)
    I2 = integral([('l', 'f')] + inner + [('l', 'f')], 2, 2, basis) if gauge else 0
    return I1 - (1 - xi) * I2
