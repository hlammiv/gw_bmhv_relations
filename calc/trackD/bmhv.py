"""Minimal BMHV toolkit for track D.

Gamma algebra: explicit Euclidean Clifford matrices in 4+n dimensions (n = 0,2,4,...), with
g5 = g0 g1 g2 g3, so that {g5, gbar} = 0 and [g5, ghat] = 0.  In this realization
gbar^mu = gamma4^mu (x) 1 and ghat^a = (+-gamma5_4) (x) Gamma^a.  Any contraction identity of the formal
BMHV algebra has coefficients polynomial in n = d-4, so evaluating at several even n and
interpolating gives the exact d-dimensional result.  The largest n supplied is always held out as a check;
the polynomial degree is therefore (number of points - 2), e.g. degree 1 for the y coefficient in d2_fourfermi.py.

One-loop integrals (Euclidean, massless, one external momentum p, |p| = 1, p along axis 3, which
is a 4-dimensional direction):
    int d^dk/(2pi)^d (k^2)^-a ((k-p)^2)^-b = (4pi)^(-d/2) G(a,b),
    G(a,b) = Gamma(d/2-a) Gamma(d/2-b) Gamma(a+b-d/2) / (Gamma(a) Gamma(b) Gamma(d-a-b)).
Tensor numerators are reduced exactly by writing k = k3 e3 + kperp and averaging kperp over
SO(d-1):  <kp_i kp_j> = kp^2 P_ij/(d-1),  <kp^4> -> kp^4 (PP+PP+PP)/((d-1)(d+1)).
"""
import itertools
import numpy as np
import sympy as sp

K, L, dsym, nsym, eps = sp.symbols('K L d n epsilon')


def clifford(N):
    sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1, -1]).astype(complex); I = np.eye(2, dtype=complex)
    m = N // 2; gs = []
    for k in range(m):
        for s in (sx, sy):
            ops = [sz] * k + [s] + [I] * (m - k - 1)
            g = ops[0]
            for o in ops[1:]:
                g = np.kron(g, o)
            gs.append(g)
    return gs


class Alg:
    """Gamma matrices in 4+n Euclidean dimensions with BMHV gamma5."""
    def __init__(self, n):
        self.n = n; self.D = 4 + n
        self.g = clifford(self.D)
        self.dim = self.g[0].shape[0]
        self.one = np.eye(self.dim, dtype=complex)
        self.g5 = self.g[0] @ self.g[1] @ self.g[2] @ self.g[3]
        self.Pm = (self.one - self.g5) / 2   # P_- = P_L
        self.Pp = (self.one + self.g5) / 2   # P_+ = P_R
        self.idx = {'f': list(range(self.D)), 'b': [0, 1, 2, 3], 'h': list(range(4, self.D))}

    def coef(self, M, B):
        """coefficient of basis matrix B in M (trace-orthogonal projection)."""
        return np.trace(B.conj().T @ M) / np.trace(B.conj().T @ B)


def rat(x, tol=1e-9):
    x = complex(x)
    assert abs(x.imag) < tol, x
    r = sp.nsimplify(round(x.real, 10), rational=True)
    assert abs(float(r) - x.real) < tol
    return r


def interp(vals):
    """vals: dict n -> rational. Polynomial in nsym through all but the largest n; the largest n
    is used as an independent check of the polynomial ansatz."""
    ns = sorted(vals)
    pts = [(n, vals[n]) for n in ns[:-1]]
    poly = sp.expand(sp.interpolate(pts, nsym))
    assert sp.simplify(poly.subs(nsym, ns[-1]) - vals[ns[-1]]) == 0, (poly, vals)
    return poly


def _pairings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for i in range(1, len(lst)):
        rest = lst[1:i] + lst[i + 1:]
        for p in _pairings(rest):
            yield [(a, lst[i])] + p


def tensor_avg(alg, factors):
    """factors: list of matrices or tokens 'k','kb','kh' (kslash, kbar-slash, khat-slash).
    p is the unit vector along axis 3.  Returns {(npar, nperp): matrix} such that the angular
    average of the product is sum_key  k3^npar * (kperp^2)^(nperp/2) / Norm(nperp) * matrix,
    Norm(0)=1, Norm(2)=d-1, Norm(4)=(d-1)(d+1)."""
    slots = [i for i, f in enumerate(factors) if isinstance(f, str)]
    out = {}
    for mask in itertools.product((0, 1), repeat=len(slots)):   # 1 = perp
        perp = [s for s, m in zip(slots, mask) if m]
        par = [s for s, m in zip(slots, mask) if not m]
        if len(perp) % 2:
            continue
        if any(factors[s] == 'kh' for s in par):
            continue                                            # p has no hat component
        total = np.zeros((alg.dim, alg.dim), complex)
        for pairing in _pairings(perp):
            ranges = []
            for (s1, s2) in pairing:
                r = [i for i in alg.idx[factors[s1][1:] or 'f'] if i in alg.idx[factors[s2][1:] or 'f'] and i != 3]
                ranges.append(r)
            for assign in itertools.product(*ranges):
                sub = {}
                for (s1, s2), i in zip(pairing, assign):
                    sub[s1] = alg.g[i]; sub[s2] = alg.g[i]
                M = alg.one
                for j, f in enumerate(factors):
                    if isinstance(f, str):
                        M = M @ (sub[j] if j in sub else alg.g[3])
                    else:
                        M = M @ f
                total += M
        key = (len(par), len(perp))
        out[key] = out.get(key, 0) + total
    return out


def weight(key):
    k3 = (K + 1 - L) / 2
    npar, nperp = key
    norm = {0: 1, 2: (dsym - 1), 4: (dsym - 1) * (dsym + 1)}[nperp]
    return k3**npar * (K - k3**2)**(nperp // 2) / norm


def G(a, b):
    d = dsym
    if a <= 0 or b <= 0:
        return sp.Integer(0)
    return sp.gamma(d / 2 - a) * sp.gamma(d / 2 - b) * sp.gamma(a + b - d / 2) / (
        sp.gamma(a) * sp.gamma(b) * sp.gamma(d - a - b))


def integrate(expr, a, b):
    """int_k expr(K,L) K^-a L^-b in units of (4pi)^(-d/2) (p^2)^(d/2-a-b+deg); expr polynomial in K, L
    with coefficients depending on d."""
    poly = sp.Poly(sp.expand(expr), K, L)
    res = 0
    for (i, j), c in poly.terms():
        res += c * G(a - i, b - j)
    return res


def expand_eps(expr, order=1):
    e = expr.subs(dsym, 4 - 2 * eps)
    return sp.series(sp.gammasimp(e), eps, 0, order).removeO()
