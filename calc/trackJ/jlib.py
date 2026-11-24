"""Track J common library.
(1) loads the colour-ordered kernels K^{chi}_{mu..}(p..) written by j1_kernels.wl
    (m^0 coefficient of J_m = i m Tr[alpha_A g5 (D+m)^-1], units 1/(4pi)^(d/2));
(2) matrix-valued Fourier polynomials on a torus (exact derivatives, exact products),
    used to evaluate local functionals and their gauge variations without any ansatz.
Conventions: Euclidean, D = gamma_mu (d_mu + i R_mu P_R + i L_mu P_L), fields hermitian matrices,
X(x) = sum_n X[n] exp(i n.x);  'integral' = zero mode (per unit volume)."""
import json, itertools, os
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))

def load_kernels(dim):
    raw = json.load(open(os.path.join(HERE, f'kernels_d{dim}.json')))
    ker = {}
    for n, chi, mus, rules in raw:
        terms = []
        for ex, re, im in rules:
            c = complex(float(Fraction(re)), float(Fraction(im)))
            terms.append((np.array(ex, dtype=int).reshape(n, dim), c, (Fraction(re), Fraction(im))))
        ker[(n, chi, tuple(mus))] = terms
    return ker

def keval(ker, n, chi, mus, ps):
    """K^{chi}_{mus}(p_1..p_n); ps = array (n,dim)."""
    t = ker.get((n, chi, tuple(mus)))
    if t is None: return 0.0
    ps = np.asarray(ps, dtype=float)
    return sum(c*np.prod(ps**ex) for ex, c, _ in t)

# ---------------- Fourier polynomials ----------------
class FP:
    """matrix-valued Fourier polynomial: dict {momentum tuple: N x N complex array}"""
    def __init__(self, d=None): self.d = dict(d) if d else {}
    def __add__(s, o):
        r = dict(s.d)
        for k, v in o.d.items(): r[k] = r.get(k, 0) + v
        return FP(r)
    def __sub__(s, o): return s + (-1)*o
    def __rmul__(s, c): return FP({k: c*v for k, v in s.d.items()})
    def __mul__(s, o):
        r = {}
        for k1, v1 in s.d.items():
            for k2, v2 in o.d.items():
                k = tuple(a+b for a, b in zip(k1, k2))
                r[k] = r.get(k, 0) + v1 @ v2
        return FP(r)
    def D(s, mu): return FP({k: 1j*k[mu]*v for k, v in s.d.items()})
    def integ_tr(s):
        z = [v for k, v in s.d.items() if not any(k)]
        return np.trace(z[0]) if z else 0.0
    def reflect(s, axis=0): return FP({tuple(-x if i == axis else x for i, x in enumerate(k)): v for k, v in s.d.items()})

def comm(a, b): return a*b - b*a

def rand_field(rng, dim, N, nmodes=2, kmax=1, hermitian=True, abelian=False):
    """random hermitian matrix field with nmodes +- momentum pairs"""
    d = {}
    while len(d) < 2*nmodes:
        k = tuple(int(x) for x in rng.integers(-kmax, kmax+1, size=dim))
        if not any(k) or k in d: continue
        m = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))
        if abelian: m = np.diag(np.diag(m))
        d[k] = m; d[tuple(-x for x in k)] = m.conj().T
    return FP(d)

def rand_vec(rng, dim, N, **kw):
    """dim components sharing one random set of momenta (keeps the number of modes small)"""
    base = rand_field(rng, dim, N, **kw); out = [base]
    for _ in range(dim-1):
        d = {}
        for k in base.d:
            if k in d: continue
            m = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))
            if kw.get('abelian'): m = np.diag(np.diag(m))
            d[k] = m; d[tuple(-x for x in k)] = m.conj().T
        out.append(FP(d))
    return out

_KT = {}
def _ktensor(ker, dim, n, cs):
    """dense representation: (coef[dim^n, nterms], exps[nterms, n*dim]) for kernel (n,cs)"""
    key = (id(ker), n, cs)
    if key not in _KT:
        mons = {}; rows = []
        for mus in itertools.product(range(dim), repeat=n):
            for ex, c, _ in ker.get((n, cs, mus), []):
                mons.setdefault(tuple(ex.reshape(-1)), len(mons))
        coef = np.zeros((dim**n, max(len(mons), 1)), dtype=complex)
        for i, mus in enumerate(itertools.product(range(dim), repeat=n)):
            for ex, c, _ in ker.get((n, cs, mus), []):
                coef[i, mons[tuple(ex.reshape(-1))]] += c
        exps = np.array(list(mons.keys()), dtype=float).reshape(len(mons), n*dim) if mons else np.zeros((1, n*dim))
        _KT[key] = (coef, exps, len(mons) > 0)
    return _KT[key]

def _stack(vec, dim):
    """list of dim FPs -> (modes list, array [nmodes, dim, N, N])"""
    modes = sorted(set(k for X in vec for k in X.d))
    N = next(iter(vec[0].d.values())).shape[0] if vec[0].d else next(v for X in vec for v in X.d.values()).shape[0]
    arr = np.zeros((len(modes), dim, N, N), dtype=complex)
    for mu, X in enumerate(vec):
        for k, v in X.d.items(): arr[modes.index(k), mu] = v
    return modes, arr

_SUB = 'abcdefgh'
def _slots(ker, dim, alphaA, slotfields, cs):
    """sum_p tr[alphaA(-sum p) X1_{mu1}(p1)...Xn_{mun}(pn)] K^{cs}_{mu}(p)"""
    n = len(slotfields)
    coef, exps, nz = _ktensor(ker, dim, n, cs)
    if not nz: return 0.0
    st = [_stack(v, dim) for v in slotfields]
    tot = 0.0
    lets = 'mnrs'[:n]
    sub = ','.join(['%s%s%s' % (lets[j], _SUB[j], _SUB[j+1]) for j in range(n)])
    for combo in itertools.product(*[range(len(s[0])) for s in st]):
        ps = [st[j][0][c] for j, c in enumerate(combo)]
        a = alphaA.d.get(tuple(-sum(p[i] for p in ps) for i in range(dim)))
        if a is None: continue
        pv = np.array(ps, dtype=float).reshape(-1)
        with np.errstate(divide='ignore', invalid='ignore'):
            mon = np.prod(np.where(exps > 0, pv[None, :]**exps, 1.0), axis=1)
        K = (coef @ mon).reshape((dim,)*n)
        # tr[a X1 X2 ...] contracted with K
        # tr[a X1_{m} X2_{n} ...] K_{mn..}: contract slot by slot from the right
        T = K
        M = None
        for j in range(n-1, -1, -1):
            Xj = st[j][1][combo[j]]                      # [dim, N, N]
            if M is None: M = np.einsum('...m,mab->...ab', T, Xj)
            else: M = np.einsum('mab,...mbc->...ac', Xj, M)
        tot += np.einsum('ab,ba->', a, M)
    return tot

def Delta(ker, dim, alphaA, fields, nmax=None, only=None, dfields=None):
    """m^0 part of the Jacobian, in units 1/(4pi)^(d/2):
       sum_n sum_chi sum_p tr[ alphaA(-sum p) X^{chi1}_{mu1}(p1)... ] K(p1..pn).
       fields = {'R': [FP]*dim, 'L': [FP]*dim} (omit 'L' for the sterile-partner model).
       If dfields is given: exact first variation fields -> fields + dfields (multilinearity)."""
    nmax = nmax or dim
    tot = 0.0
    for n in range(1, nmax+1):
        if only is not None and n != only: continue
        for chi in itertools.product(*[list(fields.keys())]*n):
            cs = ''.join(chi)
            if dfields is None:
                tot += _slots(ker, dim, alphaA, [fields[c] for c in chi], cs)
            else:
                for j in range(n):
                    sl = [fields[c] for c in chi]; sl[j] = dfields[chi[j]]
                    tot += _slots(ker, dim, alphaA, sl, cs)
    return tot

def gauge_var(alphaR, alphaL, fields):
    """delta X_mu = -d_mu a + i[a, X_mu] for X=R (a=alphaR) and X=L (a=alphaL)"""
    out = {}
    for c, a in (('R', alphaR), ('L', alphaL)):
        if c in fields:
            out[c] = [(-1)*a.D(mu) + 1j*comm(a, X) for mu, X in enumerate(fields[c])]
    return out

def shift(fields, dfields, s):
    return {c: [X + s*dX for X, dX in zip(fields[c], dfields[c])] for c in fields}

def dirderiv(F, fields, dfields, deg=4, radius=0.03):
    """exact first directional derivative of a polynomial functional F (degree <= deg in the fields):
    discrete Fourier transform on the circle |s| = radius (exact for polynomials; the radius balances the
    size of the terms since the variation d alpha is large for high momenta)."""
    M = deg + 1
    ss = radius*np.exp(2j*np.pi*np.arange(M)/M)
    vals = np.array([F(shift(fields, dfields, s)) for s in ss])
    return np.sum(vals/ss)/M

def ip(X, Y):
    """integral tr(X Y) without forming the full product"""
    tot = 0.0
    for k, v in X.d.items():
        w = Y.d.get(tuple(-x for x in k))
        if w is not None: tot += np.einsum('ab,ba->', v, w)
    return tot

def refl_fields(fields, axis=0):
    out = {}
    for c in fields:
        out[c] = [(-1 if mu == axis else 1)*X.reflect(axis) for mu, X in enumerate(fields[c])]
    return out

def _rm(rng, N, abelian):
    m = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))
    return np.diag(np.diag(m)) if abelian else m

class Cfg:
    """random test configuration on the momentum lattice {a k1 + b k2}: vector fields carry +-k1, +-k2,
    gauge parameters carry all a k1 + b k2 with |a|+|b| <= order (so that momentum conservation can be met)."""
    def __init__(self, rng, dim, N, abelian=False, kmax=3, order=None):
        self.rng, self.dim, self.N, self.ab = rng, dim, N, abelian
        self.order = order if order is not None else dim - 1
        while True:
            k1, k2 = rng.integers(-kmax, kmax+1, size=(2, dim))
            if np.linalg.matrix_rank(np.array([k1, k2])) == 2 and np.all(k1 != 0) and np.all(k2 != 0): break
        self.k1, self.k2 = k1, k2
    def vec(self):
        out = []
        for _ in range(self.dim):
            d = {}
            for k in (self.k1, self.k2):
                m = _rm(self.rng, self.N, self.ab); d[tuple(int(x) for x in k)] = m; d[tuple(int(-x) for x in k)] = m.conj().T
            out.append(FP(d))
        return out
    def par(self):
        d = {}; o = self.order
        for a in range(-o, o+1):
            for b in range(-o, o+1):
                if abs(a)+abs(b) > o: continue
                k = tuple(int(x) for x in a*self.k1 + b*self.k2)
                if k in d: continue
                m = _rm(self.rng, self.N, self.ab)
                if not any(k): d[k] = m + m.conj().T
                else: d[k] = m; d[tuple(-x for x in k)] = m.conj().T
        return FP(d)
