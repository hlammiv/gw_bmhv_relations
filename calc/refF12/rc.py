"""refF12 common code (referee of Track F10 / J1).  Written from scratch; imports nothing from calc/track* or calc/ref*.

Representation (deliberately different from the worker's oscillator-Wick 'cyc' formulas):
  * transverse space per direction b in POSITION space: h_b = -d^2 + w^2 x^2 - w + 2 w n_b (n_b fermion number),
    a = (w x + d)/sqrt(2w), a^dag = (w x - d)/sqrt(2w), E(khat) = exp(i khat x), DD = sum_b sqrt(2w)(psi_b^dag a_b
    + psi_b a_b^dag), c_a = psi_a^dag - psi_a.
  * e^{-t h} as the Mehler kernel; the cyclic N-slot trace is an explicit N-dim complex Gaussian integral (matrix A
    built from coth/csch, inverted numerically per point); a, a^dag insertions are linear forms (derivatives of the
    kernel); polynomial moments by Isserlis with a complex mean.
  * fermions of all directions by explicit Jordan-Wigner matrices (no Koszul bookkeeping): each odd operator is
    expanded into (direction, psi or psi^dag, boson factor) words; Str = sum_words F_JW x prod_b Boson_b.
  * 4D: explicit gamma matrices, traces built by matrix products; the Gaussian loop momentum average by explicit
    pairings; Feynman parameters by a partition of unity phi_i = x_i^p / sum x_j^p with a Duffy (collapsed) map from
    vertex i, Gauss-Legendre in each collapsed coordinate; proper time by the trapezoid rule in u = ln T.
Amplitude (cyclic order 1..N, V_i G(l + r_i)):
  A = int d^4l/(2pi)^4 (1/2) tr4[g5 ...] Str[(-1)^F V_1 G(l+r_1) ... V_N G(l+r_N)],
  G(q) = (-i qslash + DD) int dt e^{-t (q^2 + H)},  V_i = gamma^mu E(kh_i) or c_a E(kh_i);  k_i = r_{i-1} - r_i.
"""
import itertools
import numpy as np
from math import factorial
from scipy.special import roots_legendre

# ------------------------------------------------------------------------------------------------ Dirac algebra
_sx = np.array([[0, 1], [1, 0]], complex); _sy = np.array([[0, -1j], [1j, 0]], complex)
_sz = np.array([[1, 0], [0, -1]], complex); _1 = np.eye(2, dtype=complex); _0 = np.zeros((2, 2), complex)
GAM = np.array([np.block([[_0, -1j * s], [1j * s, _0]]) for s in (_sx, _sy, _sz)] + [np.block([[_0, _1], [_1, _0]])])
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
for a in range(4):
    assert np.allclose(GAM[a], GAM[a].conj().T)
    for b in range(4):
        assert np.allclose(GAM[a] @ GAM[b] + GAM[b] @ GAM[a], 2 * (a == b) * np.eye(4))
assert np.allclose(G5 @ G5, np.eye(4)) and np.allclose(G5, G5.conj().T)
EPS = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    EPS[p] = np.linalg.det(np.eye(4)[list(p)])
assert np.isclose(np.trace(G5 @ GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]).real, 4.0)
L = 'abcdefghijklmnopqrstuvwxy'

_trcache = {}
def trace_tensor(kinds):
    """kinds: list of 'g' (free 4D index) or '1'; returns tr[g5 prod] as tensor over the 'g' slots in order."""
    key = tuple(kinds)
    if key not in _trcache:
        M = G5.copy()[None]                         # (flat_idx, 4, 4)
        nfree = 0
        for k in kinds:
            if k == 'g':
                M = np.einsum('fij,ajk->faik', M, GAM).reshape(-1, 4, 4); nfree += 1
        tr = np.einsum('fii->f', M)
        _trcache[key] = tr.reshape((4,) * nfree) if nfree else tr[0]
    return _trcache[key]

# ------------------------------------------------------------------------------------------------ fermions (JW)
class JW:
    def __init__(self, d):
        self.d = d; self.dim = 2**d
        self.pop = np.array([bin(s).count('1') for s in range(self.dim)])
        self.sgnF = (-1.0)**self.pop
        self.cre = []; self.ann = []
        for b in range(d):
            C = np.zeros((self.dim, self.dim))
            for s in range(self.dim):
                if not (s >> b) & 1:
                    sign = (-1.0)**bin(s & ((1 << b) - 1)).count('1')
                    C[s | (1 << b), s] = sign
            self.cre.append(C); self.ann.append(C.T.copy())
        for b in range(d):
            for c in range(d):
                ac = self.ann[b] @ self.cre[c] + self.cre[c] @ self.ann[b]
                assert np.allclose(ac, (b == c) * np.eye(self.dim))
                assert np.allclose(self.cre[b] @ self.cre[c] + self.cre[c] @ self.cre[b], 0)

    def op(self, b, typ):
        return self.cre[b] if typ == '+' else self.ann[b]


# ------------------------------------------------------------------------------------------------ bosons (Mehler)
def _hyp(tau):
    e2 = np.exp(-2 * tau); om = -np.expm1(-2 * tau)
    coth = (1 + e2) / om
    csch = 2 * np.exp(-tau) / om
    logsh = tau + np.log(om) - np.log(2.0)
    return coth, csch, logsh


def _helmert(N):
    U = np.zeros((N, N)); U[:, 0] = 1 / np.sqrt(N)
    for k in range(1, N):
        U[:k, k] = 1.0; U[k, k] = -k; U[:, k] /= np.sqrt(k * (k + 1))
    assert np.allclose(U.T @ U, np.eye(N))
    return U


class Gauss:
    """the N-slot cyclic Mehler Gaussian for one direction (shape P points), in the rotated basis
    (zero mode 1/sqrt(N), Helmert complement V).  Kernel exponent written as -w[csch (x-y)^2 + tanh(tau/2)(x^2+y^2)]/2
    so that the near-zero mode is never obtained by cancellation; block (Schur) inverse."""

    def __init__(self, ts, w):
        N = len(ts); P = ts[0].shape[0]
        self.N, self.w = N, w
        U = _helmert(N); self.U = U; V = U[:, 1:]
        Lap = np.zeros((P, N, N)); m = np.zeros((P, N))
        self.csch, self.th2 = [], []
        logZ = np.zeros(P)
        for i in range(N):
            j = (i + 1) % N
            tau = 2 * w * ts[i]
            co, cs, lsh = _hyp(tau)
            th2 = np.tanh(tau / 2)
            self.csch.append(cs); self.th2.append(th2)
            e = np.zeros(N); e[i] += 1; e[j] -= 1
            Lap += w * cs[:, None, None] * np.outer(e, e)[None]
            m[:, i] += w * th2; m[:, j] += w * th2
            logZ += 0.5 * (np.log(w / (2 * np.pi)) - lsh) + w * ts[i]
        a = m.sum(1) / N                                   # zero-mode block (exact)
        c = np.einsum('ik,pi->pk', V, m) / np.sqrt(N)       # V^T M 1 / sqrt(N)
        B = np.einsum('ik,pij,jl->pkl', V, Lap, V) + np.einsum('ik,pi,il->pkl', V, m, V)
        Binv = np.linalg.inv(B)
        sgn, ldB = np.linalg.slogdet(B)
        assert np.all(sgn > 0)
        Bc = np.einsum('pkl,pl->pk', Binv, c)
        sch = a - np.einsum('pk,pk->p', c, Bc)
        assert np.all(sch > 0)
        Sig = np.zeros((P, N, N))
        Sig[:, 0, 0] = 1 / sch
        Sig[:, 0, 1:] = -Bc / sch[:, None]; Sig[:, 1:, 0] = -Bc / sch[:, None]
        Sig[:, 1:, 1:] = Binv + np.einsum('pk,pl->pkl', Bc, Bc) / sch[:, None, None]
        self.Sig = Sig                                       # covariance in rotated coordinates
        self.logZ0 = logZ + 0.5 * N * np.log(2 * np.pi) - 0.5 * (np.log(sch) + ldB)

    def lin(self, i, typ):
        """rotated linear form (P, N) of (w x +- d) acting on the first argument of kernel i; 'm': w x + d,
        'p': w x - d.  d_x log K(x,y) = -w[csch (x - y) + tanh(tau/2) x]."""
        N = self.N; j = (i + 1) % N; U = self.U
        s = 1.0 if typ == 'm' else -1.0
        cs, th2 = self.csch[i], self.th2[i]
        # w x + s d_x  ->  x_i [w - s w th2] - s w cs (x_i - x_j)
        diff = U[i, 1:] - U[j, 1:]
        l = np.zeros((cs.shape[0], N))
        l[:, 0] = (self.w - s * self.w * th2) / np.sqrt(N)
        l[:, 1:] = (self.w - s * self.w * th2)[:, None] * U[i, 1:][None] - s * self.w * cs[:, None] * diff[None]
        return l

    def factor(self, khb, ins):
        """Tr_B[prod_i e^{i kh_i x} (A_i) e^{-t_i h}] for one direction; ins: tuple of (slot, typ)."""
        khb = np.asarray(khb, float)
        bt = 1j * (self.U.T @ khb)
        bt[0] = 1j * khb.sum() / np.sqrt(self.N)
        mu = self.Sig @ bt                                     # (P, N)
        quad = np.einsum('i,pij,j->p', bt, self.Sig, bt)
        base = np.exp(self.logZ0 + 0.5 * quad)
        if not ins:
            return base
        ls = [self.lin(i, t) for (i, t) in ins]
        sing = [np.einsum('pi,pi->p', l, mu) for l in ls]
        pair = {}
        for m in range(len(ls)):
            for n in range(m + 1, len(ls)):
                pair[(m, n)] = np.einsum('pi,pij,pj->p', ls[m], self.Sig, ls[n])

        def mom(idx):
            if not idx:
                return 1.0
            a, rest = idx[0], idx[1:]
            tot = sing[a] * mom(rest)
            for k, c in enumerate(rest):
                tot = tot + pair[(a, c)] * mom(rest[:k] + rest[k + 1:])
            return tot
        return base * mom(tuple(range(len(ls))))


def transverse(ts, kh, pol, S, w, jw=None, gs=None):
    """Str[(-1)^F prod_i c_{pol_i}^{[pol_i]} E(kh_i) DD^{[i in S]} e^{-t_i H}] (full value, P points).
    ts: list of N arrays; kh: (N, d); pol: list (None or direction); S: set of 0-based slots."""
    kh = np.asarray(kh, float); N, d = kh.shape
    jw = jw or JW(d)
    gs = gs or [Gauss(ts, w) for _ in range(1)]
    G = gs[0]                                       # the Gaussian matrix does not depend on the direction
    chain = []
    for i in range(N):
        if pol[i] is not None:
            chain.append((i, 'c', pol[i]))
        if i in S:
            chain.append((i, 'D', None))
    opts = []
    for (i, kind, a) in chain:
        if kind == 'c':
            opts.append([(i, a, '+', None, 1.0), (i, a, '-', None, -1.0)])
        else:
            opts.append([(i, b, t, bt, 1.0) for b in range(d) for (t, bt) in (('+', 'm'), ('-', 'p'))])
    P = ts[0].shape[0]
    edg = [np.exp(-2 * w * ts[i][:, None] * jw.pop[None, :]) for i in range(N)]
    bcache = {}
    tot = np.zeros(P, complex)
    for word in itertools.product(*opts):
        # boson insertions per direction must balance only in expectation; fermions: equal numbers of +/- per dir
        ok = True
        for b in range(d):
            npl = sum(1 for o in word if o[1] == b and o[2] == '+'); nmi = sum(1 for o in word if o[1] == b and o[2] == '-')
            if npl != nmi:
                ok = False; break
        if not ok:
            continue
        coef = np.prod([o[4] for o in word])
        # fermion trace
        M = None
        for i in range(N):
            Oi = np.eye(jw.dim)
            for o in word:
                if o[0] == i:
                    Oi = Oi @ jw.op(o[1], o[2])
            if M is None:
                M = Oi[None] * edg[i][:, None, :]
            else:
                M = np.einsum('pij,jk->pik', M, Oi) * edg[i][:, None, :]
        F = np.einsum('pii,i->p', M, jw.sgnF)
        if not np.any(F):
            continue
        val = coef * F
        for b in range(d):
            ins = tuple((o[0], o[3]) for o in word if o[1] == b and o[3] is not None)
            key = (b, ins)
            if key not in bcache:
                bcache[key] = G.factor(kh[:, b], ins)
            val = val * bcache[key]
        tot += val
    return tot


# ------------------------------------------------------------------------------------------------ quadrature
def simplex_rule(N, n, p=4):
    """nodes (M, N) barycentric, weights for LEBESGUE measure on {x>=0, sum x = 1} in N-1 coordinates (vol 1/(N-1)!).
    Partition of unity phi_i = x_i^p / sum_j x_j^p; Duffy map with apex at vertex i."""
    g, wg = roots_legendre(n); g = 0.5 * (g + 1); wg = 0.5 * wg
    dim = N - 1
    grids = np.meshgrid(*([g] * dim), indexing='ij'); wgr = np.meshgrid(*([wg] * dim), indexing='ij')
    U = [q.ravel() for q in grids]; WU = np.prod([q.ravel() for q in wgr], axis=0)
    # collapsed coordinates on the standard simplex y_k >= 0, sum y <= 1, apex y = 0
    y = np.zeros((len(WU), dim)); jac = np.ones(len(WU))
    rho = U[0]; rem = rho.copy(); jac *= rho**(dim - 1)
    for k in range(dim - 1):
        y[:, k] = rem * U[k + 1]
        jac *= (1 - U[k + 1])**(dim - 2 - k)
        rem = rem * (1 - U[k + 1])
    y[:, dim - 1] = rem
    nodes, wts = [], []
    for i in range(N):
        others = [j for j in range(N) if j != i]
        X = np.zeros((len(WU), N))
        X[:, others] = y
        X[:, i] = 1 - y.sum(1)
        X = np.clip(X, 0, 1)
        phi = X[:, i]**p / np.sum(X**p, axis=1)
        nodes.append(X); wts.append(WU * jac * phi)
    X = np.vstack(nodes); W = np.concatenate(wts)
    return X, W


def _pairings(lst):
    lst = list(lst)
    if not lst:
        yield []
        return
    a = lst[0]
    for k in range(1, len(lst)):
        for rest in _pairings(lst[1:k] + lst[k + 1:]):
            yield [(a, lst[k])] + rest


# ------------------------------------------------------------------------------------------------ amplitude
def amp(r, kh, w, pol=None, n=8, umin=-12.0, umax=12.0, du=0.1, chunk=60, subtract=None, p=4):
    """colour-ordered odd amplitude; returns tensor over 4D-polarized legs (leg order).
    subtract: for N = 3 with Khat = 0, subtract e^{-T} from the pointwise 1/T term (proper-time order); default auto."""
    r = np.asarray(r, float); N = r.shape[0]
    kh = np.asarray(kh, float)
    if kh.ndim == 1:
        kh = kh[:, None]
    d = kh.shape[1]
    pol = [None] * N if pol is None else list(pol)
    Khat = kh.sum(0)
    if subtract is None:
        subtract = (N == 3 and np.allclose(Khat, 0))
    X, W = simplex_rule(N, n, p)
    u = np.arange(umin, umax + 1e-12, du); T = np.exp(u)
    wT = du * T * T**(N - 3)
    n4 = [i for i in range(N) if pol[i] is None]
    out = np.zeros((4,) * len(n4), complex)
    jw = JW(d)
    vpar = sum(p_ is not None for p_ in pol) % 2
    Slist = [set(S) for m in range(N + 1) for S in itertools.combinations(range(N), m) if (m + vpar) % 2 == 0]
    for c0 in range(0, len(W), chunk):
        x = X[c0:c0 + chunk]; wx = W[c0:c0 + chunk]
        R = x @ r
        Delta = np.maximum(x @ np.sum(r * r, 1) - np.sum(R * R, 1), 0)
        s = r[None, :, :] - R[:, None, :]                      # (nx, N, 4)
        nx = len(wx)
        # flatten (x, T)
        Tp = np.tile(T, nx); xi = np.repeat(np.arange(nx), len(T))
        ts = [x[xi, i] * Tp for i in range(N)]
        ts = [np.maximum(t, 1e-300) for t in ts]
        base = (wx[xi] * np.tile(wT, nx)) * np.exp(-Delta[xi] * Tp) / (32 * np.pi**2)
        G = Gauss(ts, w)
        for S in Slist:
            TF = transverse(ts, kh, pol, S, w, jw=jw, gs=[G])
            if not np.any(TF):
                continue
            mlist = [i for i in range(N) if i not in S]
            kinds = []
            for i in range(N):
                if pol[i] is None:
                    kinds.append('g')
                if i not in S:
                    kinds.append('g')
            if len(kinds) < 4:
                continue
            Ttr = trace_tensor(kinds)
            # index letters: 4D-pol legs get 'A'.., numerator slots get letters
            labs_mu = {i: L[k] for k, i in enumerate(n4)}
            for q in range(0, len(mlist) + 1, 2):
                for Q in itertools.combinations(mlist, q):
                    for pr in _pairings(Q):
                        g = base * TF * (-1j)**len(mlist) * (2 * Tp)**(-q / 2)
                        if subtract and N == 3 and not S and q == 2 and all(pp is None for pp in pol):
                            g = g - (wx[xi] * np.tile(wT, nx)) * np.exp(-Tp) / (32 * np.pi**2) * (-1j)**3 * (2 * Tp)**(-1)
                        # sum over points per x: gx (nx,)
                        gx = np.zeros(nx, complex)
                        np.add.at(gx, xi, g)
                        lab_alpha = {}
                        cnt = iter(L[len(n4):])
                        for (a_, b_) in pr:
                            lb = next(cnt); lab_alpha[a_] = lb; lab_alpha[b_] = lb
                        free = [i for i in mlist if i not in Q]
                        for i in free:
                            lab_alpha[i] = next(cnt)
                        sub = ''
                        for i in range(N):
                            if pol[i] is None:
                                sub += labs_mu[i]
                            if i not in S:
                                sub += lab_alpha[i]
                        ops = ['Z'] + ['Z' + lab_alpha[i] for i in free]
                        Wt = np.einsum(','.join(ops) + '->' + ''.join(lab_alpha[i] for i in free), gx,
                                       *[s[:, i, :] for i in free])
                        res = np.einsum(sub + ',' + ''.join(lab_alpha[i] for i in free) + '->'
                                        + ''.join(labs_mu[i] for i in n4), Ttr, Wt)
                        out += res
    return out


def legs_r(ks):
    """r_i = -(k_1 + ... + k_i), so k_i = r_{i-1} - r_i (cyclic, r_N = 0 for conserved k)."""
    return -np.cumsum(np.asarray(ks, float), axis=0)


def epskk(a, b):
    return np.einsum('xyab,a,b->xy', EPS, a, b)


def coef(M, a, b):
    E = epskk(a, b); c = np.sum(M * E) / np.sum(E * E)
    return c, np.linalg.norm(M - c * E) / (abs(c) * np.linalg.norm(E) + 1e-300)
