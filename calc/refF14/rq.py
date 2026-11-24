"""refF14: referee evaluator for J1c/F12 (K-hat = 0 odd box with four bulk legs).  Written from scratch for this
report; imports nothing from calc/track* or calc/ref*.

Model (as stated in F4--F13):  colour-ordered odd amplitude, cyclic order 0..N-1,
  A = int d^4l/(2pi)^4 (1/2) tr4[g5 V_0 G(l+r_0) ... V_{N-1} G(l+r_{N-1})] x Str[(-1)^F (transverse operators)],
  G(q) = (-i qslash + DD) int dt e^{-t(q^2 + H)},  H = DD^2 = 2w sum_b (a_b^+ a_b + psi_b^+ psi_b),
  DD = sum_b sqrt(2w)(psi_b^+ a_b + psi_b a_b^+),  V^mu = gamma^mu E(khat),  V^a = c_a E(khat),  c_a = psi_a^+ - psi_a,
  E(khat) = exp(i khat.x),  x_b = (a_b + a_b^+)/sqrt(2w);  slot i = V_i, then numerator, then e^{-t_i H}.

Representation used here (different from both earlier codes):
  * transverse part: FULL thermal Wick theorem for bosons AND fermions.  With tau_i = 2 w t_i, beta = sum tau, the
    supertrace of one direction is Z_B Z_F < ... > with Z_B Z_F = (1-q)^{-1} (1-q) = 1 exactly (q = e^{-beta}); the
    fermion density (-1)^F q^{n} = (-q)^{n} is Gaussian, so fermions are contracted with a Pfaffian of
    <psi_X psi^+_Y> = e^{-arc(X->Y)}/(1-q), <psi^+_Y psi_X> = -e^{-arc(X->Y)}/(1-q) (arc = forward cyclic proper-time
    distance in operator order), bosons with the same kernel for <a_X a^+_Y> in either order, the exponentials
    E = exp(kappa(a + a^+)) by the Gaussian cumulant Phi = K~^2 coth(beta/2)/2 + sum_{e<f} kappa_e kappa_f g(d_ef),
    g(d) = -(1-e^{-d})(1-e^{-(beta-d)})/(1-q), and linear shifts of the a, a^+ insertions.  Directions are separated
    with a Koszul sign.  (Rf13 used Fock-state paths for fermions and a BCH kernel; the worker 'cyc' formulas.)
  * Dirac matrices: chiral (Weyl) representation, g5 = g0 g1 g2 g3, tr[g5 g g g g] = 4 eps checked.
  * Feynman parameters: collapsed (Duffy-type) coordinates x1 = u1, x2 = (1-u1)u2, ... with TANH-SINH (double
    exponential) nodes in every u, complements 1-u kept exactly; Delta = (1/2) sum_ij x_i x_j |r_i - r_j|^2 and
    s_i = sum_j x_j (r_i - r_j) without cancellation.  Proper time: trapezoid in ln T, x summed at every T first.
"""
import itertools
import os
import numpy as np

# ------------------------------------------------------------------ Dirac algebra (chiral rep, Euclidean, hermitian)
_s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
_0 = np.zeros((2, 2), complex); _1 = np.eye(2, dtype=complex)
GAM = np.array([np.block([[_0, -1j * s], [1j * s, _0]]) for s in _s] + [np.block([[_0, _1], [_1, _0]])])
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
for a in range(4):
    assert np.allclose(GAM[a], GAM[a].conj().T)
    for b in range(4):
        assert np.allclose(GAM[a] @ GAM[b] + GAM[b] @ GAM[a], 2.0 * (a == b) * np.eye(4))
assert np.allclose(G5 @ G5, np.eye(4))
EPS = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    EPS[p] = np.linalg.det(np.eye(4)[list(p)])
_TRC = {}


def trace_tensor(m):
    """tr[g5 g_{i1} ... g_{im}] as an array of shape (4,)*m."""
    if m not in _TRC:
        M = G5.reshape(1, 4, 4)
        for _ in range(m):
            M = np.einsum('aij,bjk->abik', M, GAM).reshape(-1, 4, 4)
        _TRC[m] = np.trace(M, axis1=1, axis2=2).reshape((4,) * m) if m else np.trace(G5)
    return _TRC[m]


assert np.allclose(trace_tensor(4), 4 * EPS)
assert np.allclose(trace_tensor(2), 0)


def epsv(k):
    return np.einsum('abcd,d->abc', EPS, k)


def fit_eps(M, ks):
    B = np.array([epsv(k).ravel() for k in ks]).T.astype(complex)
    c, *_ = np.linalg.lstsq(B, M.ravel(), rcond=None)
    return c, np.linalg.norm(M.ravel() - B @ c) / (np.linalg.norm(M.ravel()) + 1e-300)


def legs_r(ks):
    """propagator offsets r_i = -(k_0 + ... + k_i); k_i = r_{i-1} - r_i, r_{N-1} = 0."""
    return -np.cumsum(np.asarray(ks, float), axis=0)


# ------------------------------------------------------------------ Feynman-parameter rule
def tanh_sinh(h, tmax=3.15):
    K = int(np.ceil(tmax / h))
    t = h * np.arange(-K, K + 1)
    s = 0.5 * np.pi * np.sinh(t)
    u = 1.0 / (1.0 + np.exp(-2 * s))
    v = 1.0 / (1.0 + np.exp(2 * s))
    wt = h * 0.5 * np.pi * np.cosh(t) / (2.0 * np.cosh(s)**2)
    return u, v, wt


def simplex_rule(N, h):
    """nodes x (M, N) on the simplex, weights for the measure prod_{i<N} dx_i (total 1/(N-1)!)."""
    u, v, wt = tanh_sinh(h)
    n = len(u)
    idx = [g.ravel() for g in np.meshgrid(*([np.arange(n)] * (N - 1)), indexing='ij')]
    M = len(idx[0])
    x = np.zeros((M, N)); W = np.ones(M); rem = np.ones(M)
    for k in range(N - 1):
        W = W * wt[idx[k]] * rem**1            # Jacobian factor rem_k for x_k (the last coordinate is dependent)
        x[:, k] = rem * u[idx[k]]
        rem = rem * v[idx[k]]
    x[:, N - 1] = rem
    # Jacobian of (u_0..u_{N-2}) -> (x_0..x_{N-2}) is prod_k rem_k; the loop multiplied rem_k for k = 0..N-2
    return x, W


def _check_rule():
    from math import factorial
    for N in (3, 4):
        x, W = simplex_rule(N, 0.2)
        assert abs(W.sum() - 1 / factorial(N - 1)) < 1e-12, (N, W.sum())
        val = np.sum(W * x[:, 0]**2 * x[:, 1] * x[:, N - 1])      # Dirichlet: 2! 1! 1! / (N-1+4)!
        assert abs(val - 2 / factorial(N - 1 + 4)) < 1e-12, (N, val)


_check_rule()


# ------------------------------------------------------------------ transverse part (thermal Wick)
class Arcs:
    """proper-time arcs for one grid of t_i (arrays).  Position of an operator: (slot, order), order 0 = c, 1 = E,
    2 = DD.  arc(X -> Y): forward cyclic distance in operator order (0 if Y is right after X in the same slot)."""

    def __init__(self, tau):
        self.tau = tau; self.N = len(tau)
        self.beta = sum(tau)
        self.omq = -np.expm1(-self.beta)
        self._seg = {}; self._E = {}; self._D = {}

    def seg(self, i, j):
        """sum of tau_m from slot i forward to slot j (exclusive), cyclic; seg(i, i) = 0."""
        key = (i, j)
        if key not in self._seg:
            if i == j:
                self._seg[key] = 0.0
            elif i < j:
                self._seg[key] = sum(self.tau[i:j])
            else:
                self._seg[key] = sum(self.tau[i:]) + sum(self.tau[:j])
        return self._seg[key]

    def arc(self, X, Y):
        if Y > X:
            return self.seg(X[0], Y[0])
        if X[0] == Y[0]:
            return self.beta
        return self.seg(X[0], Y[0])

    def E(self, X, Y):
        """e^{-arc(X->Y)}/(1-q)."""
        key = (X, Y)
        if key not in self._E:
            a = self.arc(X, Y)
            self._E[key] = (np.exp(-a) if not isinstance(a, float) else np.exp(-a) + 0 * self.beta) / self.omq
        return self._E[key]

    def D(self, X, Y):
        """(1 - e^{-arc(X->Y)})/(1-q)."""
        key = (X, Y)
        if key not in self._D:
            a = self.arc(X, Y)
            self._D[key] = (-np.expm1(-a) if not isinstance(a, float) else -np.expm1(-a) + 0 * self.beta) / self.omq
        return self._D[key]


def _fpf(ops, ar):
    """fermion Wick (Pfaffian) for ops = [(pos, 'p'|'d')] in operator order ('p' = psi, 'd' = psi^+)."""
    if not ops:
        return 1.0
    (P0, t0) = ops[0]
    tot = 0.0
    for k in range(1, len(ops)):
        (P1, t1) = ops[k]
        if t1 == t0:
            continue
        c = ar.E(P0, P1) if t0 == 'p' else -ar.E(P1, P0)
        sub = _fpf(ops[1:k] + ops[k + 1:], ar)
        if isinstance(sub, float) and sub == 0.0:
            continue
        tot = tot + (-1)**(k - 1) * c * sub
    return tot


def _bwick(ins, ar, shift):
    """boson Wick for insertions [(pos, 'a'|'d')] with shifts."""
    if not ins:
        return 1.0
    p, rest = ins[0], ins[1:]
    tot = shift[p] * _bwick(rest, ar, shift)
    for k, q in enumerate(rest):
        if q[1] == p[1]:
            continue
        X, Y = (p[0], q[0]) if p[1] == 'a' else (q[0], p[0])
        tot = tot + ar.E(X, Y) * _bwick(rest[:k] + rest[k + 1:], ar, shift)
    return tot


def transverse_num(ar, kh, w, pol, S, Kz):
    """Str[(-1)^F prod_i c_{pol_i}^{[pol_i]} E(kh_i) DD^{[i in S]} e^{-t_i H}] on the grid of ar.
    kh: (N, d); pol: list of None / direction; S: set of slots; Kz[b]: K_b treated as exactly 0."""
    N, d = kh.shape
    kap = 1j * kh / np.sqrt(2 * w)
    chain = []
    for i in range(N):
        if pol[i] is not None:
            chain.append(('c', i, pol[i]))
        if i in S:
            chain.append(('D', i, None))
    # per-direction Gaussian data
    Phi = []; shifts = []
    for b in range(d):
        ev = [i for i in range(N) if kh[i, b] != 0]
        Kt = 0.0 if Kz[b] else sum(kap[i, b] for i in ev)
        ph = 0.0
        if Kt != 0.0:
            ph = ph + 0.5 * Kt**2 * (2.0 - ar.omq) / ar.omq
        for x_, y_ in itertools.combinations(ev, 2):
            # g = -(1-e^{-d})(1-e^{-(beta-d)})/(1-q),  d = forward arc x->y, beta-d = forward arc y->x
            ph = ph - kap[x_, b] * kap[y_, b] * ar.D((x_, 1), (y_, 1)) * (-np.expm1(-ar.seg(y_, x_)))
        Phi.append(ph)
        sh = {}
        for i in S:
            Pa = (i, 2)
            La = Kt / ar.omq if Kt != 0.0 else 0.0
            Ld = La
            for e in ev:
                La = La - kap[e, b] * ar.D(Pa, (e, 1))       # annihilator at Pa with a^+ of E_e
                Ld = Ld - kap[e, b] * ar.D((e, 1), Pa)       # creator at Pa with a of E_e
            sh[(Pa, 'a')] = La; sh[(Pa, 'd')] = Ld
        shifts.append(sh)
    cache = {}

    def dirsum(b, elems):
        key = (b, elems)
        if key in cache:
            return cache[key]
        eP = np.exp(Phi[b]) if not (isinstance(Phi[b], float) and Phi[b] == 0.0) else 1.0
        if not elems:
            cache[key] = eP
            return eP
        opts = []
        for (kind, i) in elems:
            if kind == 'c':
                opts.append([((i, 0), 'd', None, 1.0), ((i, 0), 'p', None, -1.0)])
            else:
                opts.append([((i, 2), 'd', 'a', 1.0), ((i, 2), 'p', 'd', 1.0)])
        tot = 0.0
        shift = {}
        for (P, t), L in shifts[b].items():
            shift[(P, t)] = L
        for word in itertools.product(*opts):
            if sum(1 if o[1] == 'd' else -1 for o in word):
                continue
            F = _fpf([(o[0], o[1]) for o in word], ar)
            if isinstance(F, float) and F == 0.0:
                continue
            ins = [(o[0], o[2]) for o in word if o[2] is not None]
            Bv = _bwick(ins, ar, shift)
            tot = tot + np.prod([o[3] for o in word]) * F * Bv
        tot = tot * eP
        cache[key] = tot
        return tot

    dpos = [m for m, c in enumerate(chain) if c[0] == 'D']
    total = 0.0
    for assign in itertools.product(range(d), repeat=len(dpos)):
        dirs = [c[2] for c in chain]
        for m, b in zip(dpos, assign):
            dirs[m] = b
        if any(dirs.count(b) % 2 for b in range(d)):
            continue
        inv = sum(1 for x_ in range(len(dirs)) for y_ in range(x_ + 1, len(dirs)) if dirs[x_] > dirs[y_])
        val = (-1.0)**inv
        for b in range(d):
            elems = tuple((c[0], c[1]) for c, db in zip(chain, dirs) if db == b)
            val = val * dirsum(b, elems)
        total = total + val
    return total * (2 * w)**(len(S) / 2)


class Poly:
    """polynomial in the formal variable z = 1/(1-q) with coefficients that are arrays (or Fractions)."""
    __slots__ = ('c',)

    def __init__(self, c):
        self.c = list(c)

    def __add__(self, o):
        if not isinstance(o, Poly):
            o = Poly([o])
        n = max(len(self.c), len(o.c))
        return Poly([(self.c[k] if k < len(self.c) else 0) + (o.c[k] if k < len(o.c) else 0) for k in range(n)])
    __radd__ = __add__

    def __neg__(self):
        return Poly([-x for x in self.c])

    def __mul__(self, o):
        if not isinstance(o, Poly):
            return Poly([x * o for x in self.c])
        out = [0] * (len(self.c) + len(o.c) - 1)
        for i, a in enumerate(self.c):
            for j, b in enumerate(o.c):
                out[i + j] = out[i + j] + a * b
        return Poly(out)
    __rmul__ = __mul__


def _dirsum_poly(elems, evs, Kzero, Dfun, kap):
    """single-direction supertrace / (Z_B Z_F = 1) as a Poly in z: every contraction kernel e^{-arc(X->Y)}/(1-q) is
    written z - D_XY with D_XY = (1 - e^{-arc})/(1-q) bounded; Dfun(X, Y) gives D (array or Fraction), kap[e]."""
    def ker(X, Y):
        return Poly([-Dfun(X, Y), 1])
    Kt = 0 if Kzero else sum(kap[e] for e in evs)

    def shift(P, t):
        c0 = 0
        for e in evs:
            c0 = c0 - kap[e] * (Dfun(P, (e, 1)) if t == 'a' else Dfun((e, 1), P))
        return Poly([c0, Kt])

    def fpf(ops):
        if not ops:
            return Poly([1])
        (P0, t0) = ops[0]; tot = Poly([0])
        for k in range(1, len(ops)):
            (P1, t1) = ops[k]
            if t1 == t0:
                continue
            c = ker(P0, P1) if t0 == 'p' else -ker(P1, P0)
            tot = tot + c * fpf(ops[1:k] + ops[k + 1:]) * ((-1)**(k - 1))
        return tot

    sh = {}

    def bw(ins):
        if not ins:
            return Poly([1])
        p, rest = ins[0], ins[1:]
        if p not in sh:
            sh[p] = shift(*p)
        tot = sh[p] * bw(rest)
        for k, q in enumerate(rest):
            if q[1] == p[1]:
                continue
            X, Y = (p[0], q[0]) if p[1] == 'a' else (q[0], p[0])
            tot = tot + ker(X, Y) * bw(rest[:k] + rest[k + 1:])
        return tot
    opts = []
    for (kind, i) in elems:
        if kind == 'c':
            opts.append([((i, 0), 'd', None, 1), ((i, 0), 'p', None, -1)])
        else:
            opts.append([((i, 2), 'd', 'a', 1), ((i, 2), 'p', 'd', 1)])
    tot = Poly([0])
    for word in itertools.product(*opts):
        if sum(1 if o[1] == 'd' else -1 for o in word):
            continue
        cf = 1
        for o in word:
            cf *= o[3]
        tot = tot + fpf([(o[0], o[1]) for o in word]) * bw([(o[0], o[2]) for o in word if o[2] is not None]) * cf
    return tot


_DEG = {}


def _true_degree(elems, evs, Kzero, N):
    """exact degree in z of the word sum, from exact rational arithmetic at random rational D, kappa (the high
    coefficients that vanish identically are dropped in the floating-point evaluation)."""
    key = (elems, evs, Kzero, N)
    if key not in _DEG:
        from fractions import Fraction
        import random
        rnd = random.Random(12345)
        Dv = {}

        def Df(X, Y):
            if X[0] == Y[0]:
                return Fraction(0) if Y > X else Fraction(1)
            if (X, Y) not in Dv:
                Dv[(X, Y)] = Fraction(rnd.randint(-97, 97), rnd.randint(1, 89))
            return Dv[(X, Y)]
        kap = {e: Fraction(rnd.randint(-97, 97), rnd.randint(1, 89)) for e in evs}
        p = _dirsum_poly(elems, evs, Kzero, Df, kap)
        deg = -1
        for k, c in enumerate(p.c):
            if c != 0:
                deg = k
        _DEG[key] = deg
    return _DEG[key]


def transverse(ar, kh, w, pol, S, Kz):
    """Str[(-1)^F prod_i c_{pol_i}^{[pol_i]} E(kh_i) DD^{[i in S]} e^{-t_i H}] on the grid of ar (word sums as
    polynomials in z = 1/(1-q), exactly cancelled powers dropped; transverse_num is the plain numerical version, identical algebra)."""
    N, d = kh.shape
    kap = 1j * kh / np.sqrt(2 * w)
    chain = []
    for i in range(N):
        if pol[i] is not None:
            chain.append(('c', i, pol[i]))
        if i in S:
            chain.append(('D', i, None))
    Phi = []; EV = []
    for b in range(d):
        ev = tuple(i for i in range(N) if kh[i, b] != 0)
        EV.append(ev)
        Kt = 0.0 if Kz[b] else sum(kap[i, b] for i in ev)
        ph = 0.0
        if Kt != 0.0:
            ph = ph + 0.5 * Kt**2 * (2.0 - ar.omq) / ar.omq
        for x_, y_ in itertools.combinations(ev, 2):
            ph = ph - kap[x_, b] * kap[y_, b] * ar.D((x_, 1), (y_, 1)) * (-np.expm1(-ar.seg(y_, x_)))
        Phi.append(ph)
    cache = {}

    def dirsum(b, elems):
        key = (b, elems)
        if key in cache:
            return cache[key]
        eP = np.exp(Phi[b]) if not (isinstance(Phi[b], float) and Phi[b] == 0.0) else 1.0
        if not elems:
            cache[key] = eP
            return eP
        deg = _true_degree(elems, EV[b], bool(Kz[b]), N)
        if deg < 0:
            cache[key] = 0.0
            return 0.0

        def Df(X, Y):
            if X[0] == Y[0]:
                return 0.0 if Y > X else 1.0
            return ar.D(X, Y)
        p = _dirsum_poly(elems, EV[b], bool(Kz[b]), Df, {e: kap[e, b] for e in EV[b]})
        z = 1.0 / ar.omq
        val = 0.0
        for k in range(deg, -1, -1):          # Horner, coefficients above the exact degree dropped
            ck = p.c[k] if k < len(p.c) else 0.0
            val = val * z + ck
        val = val * eP
        cache[key] = val
        return val

    dpos = [m for m, c in enumerate(chain) if c[0] == 'D']
    total = 0.0
    for assign in itertools.product(range(d), repeat=len(dpos)):
        dirs = [c[2] for c in chain]
        for m, b in zip(dpos, assign):
            dirs[m] = b
        if any(dirs.count(b) % 2 for b in range(d)):
            continue
        inv = sum(1 for x_ in range(len(dirs)) for y_ in range(x_ + 1, len(dirs)) if dirs[x_] > dirs[y_])
        val = (-1.0)**inv
        for b in range(d):
            elems = tuple((c[0], c[1]) for c, db in zip(chain, dirs) if db == b)
            val = val * dirsum(b, elems)
        total = total + val
    return total * (2 * w)**(len(S) / 2)


# ------------------------------------------------------------------ 4D part and amplitude
def _pairings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for k in range(1, len(lst)):
        for rest in _pairings(lst[1:k] + lst[k + 1:]):
            yield [(a, lst[k])] + rest


L_ = 'abcdefghijklmnopqrstuvwxyz'
SUBTRACT = True


def amp(r, kh, w, pol=None, h=0.3, umin=-18.0, umax=22.0, du=0.2, chunk=None):
    """colour-ordered amplitude, tensor over the 4D-polarized legs (slot order)."""
    r = np.asarray(r, float); N = len(r)
    kh = np.asarray(kh, float)
    if kh.ndim == 1:
        kh = kh[:, None]
    d = kh.shape[1]
    pol = [None] * N if pol is None else list(pol)
    K = kh.sum(0); sc = max(np.abs(kh).max(), 1e-300)
    Kz = [abs(K[b]) <= 1e-12 * sc for b in range(d)]
    X, Wx = simplex_rule(N, h)
    u = np.arange(umin, umax + 1e-9, du); T = np.exp(u)
    wu = np.full(len(u), du); wu[0] = wu[-1] = du / 2              # trapezoid in ln T
    # triangle with S = {} at Khat = 0: the T^0 (nl = 1) integrand has zero x-integral only analytically
    # (int dx C2 = 0, checked in t1_checks.py); subtract e^{-T} x (its T -> 0 limit) pointwise, as is standard.
    sub_on = (N == 3 and all(Kz) and all(p is None for p in pol) and SUBTRACT)
    if chunk is None:
        chunk = max(1, int(os.environ.get("CHUNKPTS", 30000)) // len(T))
    n4 = [i for i in range(N) if pol[i] is None]
    par = (N - len(n4)) % 2
    Ss = [frozenset(c) for m in range(N + 1) for c in itertools.combinations(range(N), m) if m % 2 == par]
    Ss = [S for S in Ss if (len(n4) + N - len(S)) >= 4 and (len(n4) + N - len(S)) % 2 == 0]
    rr = np.sum((r[:, None, :] - r[None, :, :])**2, axis=2)
    # accumulate moments  Mom[S][nl][free tuple] = sum_x w_x J_nl(x) prod_{i in free} s_i(x)
    mom = {S: {} for S in Ss}
    for c0 in range(0, len(Wx), chunk):
        x = X[c0:c0 + chunk]; wx = Wx[c0:c0 + chunk]
        Delta = 0.5 * np.einsum('mi,mj,ij->m', x, x, rr)
        s = np.einsum('mj,ijc->mic', x, r[:, None, :] - r[None, :, :])      # s_i = sum_j x_j (r_i - r_j)
        tl = [(x[:, i][:, None] * T[None, :]) for i in range(N)]
        ar = Arcs([2 * w * t for t in tl])
        base = np.exp(-Delta[:, None] * T[None, :]) * T[None, :]**(N - 2) * wu[None, :]
        for S in Ss:
            TF = transverse(ar, kh, w, pol, S, Kz)
            R = [i for i in range(N) if i not in S]
            f = base * TF
            for nl in range(len(R) // 2 + 1):
                g = f * (2 * T[None, :])**(-nl)
                if sub_on and not S and nl == 1:
                    g = g - (np.exp(-T) * T**(N - 2) * wu / (2 * T))[None, :]
                J = np.sum(g, axis=1) * wx
                for free in itertools.combinations(R, len(R) - 2 * nl):
                    t_ = J.astype(complex)
                    ops = ['m']; args = [t_]
                    for k, i in enumerate(free):
                        ops.append('m' + L_[k]); args.append(s[:, i, :])
                    val = np.einsum(','.join(ops) + '->' + L_[:len(free)], *args)
                    mom[S][(nl, free)] = mom[S].get((nl, free), 0.0) + val
    out = np.zeros((4,) * len(n4), complex)
    for S in Ss:
        R = [i for i in range(N) if i not in S]
        for q in range(0, len(R) + 1, 2):
            for Lq in itertools.combinations(R, q):
                free = tuple(i for i in R if i not in Lq)
                Mv = mom[S][(q // 2, free)]
                for pr in _pairings(list(Lq)):
                    lab = {}; it = iter(L_[len(n4):])
                    for (a_, b_) in pr:
                        l_ = next(it); lab[a_] = l_; lab[b_] = l_
                    for i in free:
                        lab[i] = next(it)
                    sub = ''
                    for i in range(N):
                        if pol[i] is None:
                            sub += L_[n4.index(i)]
                        if i in R:
                            sub += lab[i]
                    outl = L_[:len(n4)]
                    fl = ''.join(lab[i] for i in free)
                    out += np.einsum(sub + ',' + fl + '->' + outl, trace_tensor(len(sub)), Mv) * (-1j)**len(R)
    return out / (32 * np.pi**2)
