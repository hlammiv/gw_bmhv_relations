"""refF7 common: referee's own three-insertion transverse factors and odd triangle (theory B, abelian).

Imports nothing from calc/trackF4 or calc/trackF5.  The 4D gamma algebra, the simplex rule and the loop-momentum
average follow calc/refF6/r2_triangle.py (earlier referee code, copied here, not imported).

Transverse factors: derived here by a generating-function method different from the worker's sympy/BCH script.
One direction:  H = 2w(N_b + N_f),  DD = sqrt(2w)(psi^+ a + psi a^+),  (-1)^F = diag(1,-1),  E(k) = exp(i k xhat),
xhat = (a + a^+)/sqrt(2w).  Chain  Str[(-1)^F E1 X1 h1 E2 X2 h2 E3 X3 h3],  h_i = exp(-t_i H).
 * move every h to the right: a factor exp(A a^+ + B a) sitting after total time tau becomes
   exp(A e^{-2w tau} a^+ + B e^{2w tau} a);
 * exp(X1)...exp(Xm) = exp(sum X) exp(1/2 sum_{i<j}[X_i,X_j]),  [A a^+ + B a, A' a^+ + B' a] = B A' - A B';
 * thermal: tr[exp(L a^+ + M a) q^N]/tr q^N = exp(L M (1+q)/(2(1-q)));
 * a, a^+ insertions = derivatives of extra factors exp(mu a), exp(lam a^+) (log Z is exactly bilinear in them);
 * fermion traces with psi^+, psi inserted, done by explicit 2x2 algebra.
n dimensions: products over directions; DD pairs are sums over directions (single-direction pairs only); the
k-independent part of a pair is tested to vanish (n-independence).
"""
import numpy as np
import itertools
from scipy.special import roots_legendre, exp1

# ------------------------------------------------------------------ gammas (chiral basis, hermitian)
_s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
_Z2, _I2 = np.zeros((2, 2)), np.eye(2)
gam = np.array([np.block([[_Z2, -1j * sk], [1j * sk, _Z2]]) for sk in _s] + [np.block([[_Z2, _I2], [_I2, _Z2]])])
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]
EPS = np.zeros((4,) * 4)
for _p in itertools.permutations(range(4)):
    EPS[_p] = np.linalg.det(np.eye(4)[list(_p)])
I4 = np.eye(4)


def sl(v):
    return np.einsum('...a,aij->...ij', v, gam)


def tr3(A, B, C):
    return np.einsum('ij,mjk,pkl,nlq,pqr,ors,psi->pmno', g5, gam, A, gam, B, gam, C, optimize=True)


def simplex_nodes(order):
    g, wg = roots_legendre(order)
    g = 0.5 * (g + 1); wg = 0.5 * wg
    V = np.eye(3); C = np.ones(3) / 3
    X, W = [], []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        A, B, D, Cc = V[i], 0.5 * (V[i] + V[j]), 0.5 * (V[i] + V[k]), C
        for a, wa in zip(g, wg):
            for b, wb in zip(g, wg):
                u, v = a * a, b * b
                p = A + u * (B - A) + v * (D - A) + u * v * (Cc - B - D + A)
                du = (B - A) + v * (Cc - B - D + A)
                dv = (D - A) + u * (Cc - B - D + A)
                jac = abs(du[0] * dv[1] - du[1] * dv[0]) * 4 * a * b
                X.append(p); W.append(wa * wb * jac)
    return np.array(X), np.array(W)


# ------------------------------------------------------------------ transverse factors (referee derivation)
def _coeffs(w, t1, t2, t3):
    """Return the bilinear machinery for one direction.
    slots in chain order: E1, X1, E2, X2, E3, X3 with tau = 0, 0, t1, t1, t1+t2, t1+t2."""
    tau = [0 * t1, 0 * t1, t1, t1, t1 + t2, t1 + t2]
    T = t1 + t2 + t3
    omQ = -np.expm1(-2 * w * T)
    n2 = (1 + np.exp(-2 * w * T)) / (2 * omQ)
    return tau, n2, omQ


def _bil(vA, vB, wA, wB, tau, n2, w):
    """bil(v, w) = n2 (sum A'_v)(sum B'_w) + 1/2 sum_{i<j} (B'_{v,i} A'_{w,j} - A'_{v,i} B'_{w,j}),
    A' = A e^{-2w tau}, B' = B e^{2w tau}.  v, w: lists over the 6 slots (None = 0).
    Written with exp(2w(tau_j - tau_i)) - 1 where possible to avoid cancellations."""
    m = len(tau)
    out = 0.0
    for i in range(m):
        for j in range(m):
            if vA[i] is not None and wB[j] is not None:
                out = out + n2 * vA[i] * wB[j] * np.exp(-2 * w * (tau[i] - tau[j]))
    for i in range(m):
        for j in range(i + 1, m):
            if vB[i] is not None and wA[j] is not None:
                out = out + 0.5 * vB[i] * wA[j] * np.exp(2 * w * (tau[i] - tau[j]))
            if vA[i] is not None and wB[j] is not None:
                out = out - 0.5 * vA[i] * wB[j] * np.exp(-2 * w * (tau[i] - tau[j]))
    return out


def factors(G, w, t1, t2, t3, want_log=False):
    """G: Gram matrix (3x3) of khat_1..3 (any n).  Returns m0 and Pr[(p,q)] = (pair supertrace)/m0 for DD at chain
    positions p<q, plus the k-independent pair constant (must be 0).
    Gram-only: every quantity below is bilinear in kappa_i = khat_i/sqrt(2w), assembled with G_ij/(2w)."""
    tau, n2, omQ = _coeffs(w, t1, t2, t3)
    Eslot = {1: 0, 2: 2, 3: 4}
    Xslot = {1: 1, 2: 3, 3: 5}
    # unit-kappa E factors: A = B = i (times kappa_j)
    def evec(j):
        A = [None] * 6; B = [None] * 6
        A[Eslot[j]] = 1j; B[Eslot[j]] = 1j
        return A, B
    # c0 = sum_ij kappa_i kappa_j bil(e_i, e_j)  ->  m0 = exp(c0)
    # use the exact symmetric-part identity: c0 = sum_{ij} G_ij/(2w) * b_ij, b_ij = bil(e_i,e_j) (sym. in sum)
    b = {}
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            Ai, Bi = evec(i); Aj, Bj = evec(j)
            b[(i, j)] = _bil(Ai, Bi, Aj, Bj, tau, n2, w)
    c0 = 0.0
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            c0 = c0 + G[i - 1, j - 1] / (2 * w) * b[(i, j)]
    m0 = np.exp(c0)
    u = [np.exp(-2 * w * t1), np.exp(-2 * w * t2), np.exp(-2 * w * t3)]
    Pr = {}
    const = {}
    for (p, q) in ((1, 2), (1, 3), (2, 3)):
        inside = [i for i in (1, 2, 3) if p <= i < q]
        outside = [i for i in (1, 2, 3) if not (p <= i < q)]
        prod_in = np.prod([u[i - 1] for i in inside], axis=0)
        prod_out = np.prod([u[i - 1] for i in outside], axis=0)
        F1 = -prod_out          # tr[(-1)^F psi^+_p ... psi_q ...]  (boson: a_p ... a^+_q)
        F2 = +prod_in           # tr[(-1)^F psi_p ... psi^+_q ...]  (boson: a^+_p ... a_q)
        tot = 0.0; cst = 0.0
        for F, (insp, insq) in ((F1, ('a', 'ad')), (F2, ('ad', 'a'))):
            def ins(slot, kind):
                A = [None] * 6; B = [None] * 6
                if kind == 'ad':
                    A[slot] = 1.0
                else:
                    B[slot] = 1.0
                return A, B
            lA, lB = ins(Xslot[p], insp)
            mA, mB = ins(Xslot[q], insq)
            c12 = _bil(lA, lB, mA, mB, tau, n2, w) + _bil(mA, mB, lA, lB, tau, n2, w)
            # c1 = sum_j kappa_j s_j,  s_j = bil(e_j, l) + bil(l, e_j)
            s = {}; r = {}
            for j in (1, 2, 3):
                Aj, Bj = evec(j)
                s[j] = _bil(Aj, Bj, lA, lB, tau, n2, w) + _bil(lA, lB, Aj, Bj, tau, n2, w)
                r[j] = _bil(Aj, Bj, mA, mB, tau, n2, w) + _bil(mA, mB, Aj, Bj, tau, n2, w)
            c1c2 = 0.0
            for i in (1, 2, 3):
                for j in (1, 2, 3):
                    c1c2 = c1c2 + G[i - 1, j - 1] / (2 * w) * s[i] * r[j]
            tot = tot + F * (c12 + c1c2)
            cst = cst + F * c12
        Pr[(p, q)] = 2 * w * tot / omQ
        const[(p, q)] = 2 * w * cst / omQ
    if want_log:
        return c0, Pr, const
    return m0, Pr, const


PAIRS = ((1, 2), (1, 3), (2, 3))
SYM = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))


def tables(w, t1, t2, t3):
    """cached t-arrays for the closed forms (precision: expm1 everywhere).  The closed forms themselves are verified
    in r0 against factors() (referee derivation) and explicit Fock matrices; they are used in the triangle only because
    the generating-function expression suffers 1/T cancellations at Khat = 0, small T."""
    e = lambda x: -np.expm1(-2 * w * x)
    return dict(u1=np.exp(-2 * w * t1), u2=np.exp(-2 * w * t2), u3=np.exp(-2 * w * t3), om1=e(t1), om2=e(t2), om3=e(t3),
                om12=e(t1 + t2), om23=e(t2 + t3), om31=e(t3 + t1), omQ=e(t1 + t2 + t3), w=w)


def from_tables(G, tb, KK=None, K2=None):
    u1, u2, u3 = tb['u1'], tb['u2'], tb['u3']; w = tb['w']
    om1, om2, om3, omQ = tb['om1'], tb['om2'], tb['om3'], tb['omQ']
    Q = u1 * u2 * u3
    if KK is None:
        K2 = G.sum(); KK = G.sum(0)
    f12 = om1 * tb['om23'] / omQ; f23 = om2 * tb['om31'] / omQ; f13 = om3 * tb['om12'] / omQ
    m0 = np.exp(-(1 + Q) / omQ * K2 / (4 * w) + (G[0, 1] * f12 + G[1, 2] * f23 + G[0, 2] * f13) / (2 * w))
    d2 = omQ**2
    Pr = {(1, 2): -u1 * u2 * (u3 * (K2 - 2 * KK[1]) + G[0, 2] * om3**2) / d2,
          (1, 3): +u1 * u3 * (u2 * (K2 - 2 * KK[0]) + G[1, 2] * om2**2) / d2,
          (2, 3): -u2 * u3 * (u1 * (K2 - 2 * KK[2]) + G[0, 1] * om1**2) / d2}
    return m0, Pr


# ------------------------------------------------------------------ explicit Fock matrices (spot checks only)
class Fock1:
    """one direction, truncated boson (Nb) x fermion (2); ordering kron(boson, fermion)."""
    def __init__(self, Nb, w):
        a = np.diag(np.sqrt(np.arange(1, Nb)), 1)
        x = (a + a.T) / np.sqrt(2 * w)
        self.ev, self.V = np.linalg.eigh(x)
        f = np.array([[0., 1.], [0., 0.]])
        Ib, If = np.eye(Nb), np.eye(2)
        self.a = np.kron(a, If); self.psi = np.kron(Ib, f)
        self.D = np.sqrt(2 * w) * (self.psi.T @ self.a + self.psi @ self.a.T)
        self.P = np.kron(Ib, np.diag([1., -1.]))
        self.lev = np.kron(np.arange(Nb), np.ones(2)) + np.kron(np.ones(Nb), np.array([0, 1]))
        self.w = w; self.Nb = Nb
        self.mask = (np.kron(np.arange(Nb), np.ones(2)) < 0.6 * Nb).astype(float)

    def E(self, k):
        return np.kron(self.V @ np.diag(np.exp(1j * k * self.ev)) @ self.V.T, np.eye(2))

    def Tr(self, k):   # translation exp(-i k phat) built from diagonalising phat
        Nb = self.Nb
        a = np.diag(np.sqrt(np.arange(1, Nb)), 1)
        p = -1j * np.sqrt(self.w / 2) * (a - a.T)
        ev, V = np.linalg.eigh(p)
        return np.kron(V @ np.diag(np.exp(-1j * k * ev)) @ V.conj().T, np.eye(2))

    def h(self, t):
        return np.diag(np.exp(-2 * self.w * t * self.lev) * self.mask)


# ------------------------------------------------------------------ odd triangle with three bulk legs
class Triangle:
    def __init__(self, order=16, lo=-46.0, hi=24.0, dv=0.05):
        self.X, self.W = simplex_nodes(order)
        self.v = np.arange(lo, hi + dv / 2, dv)
        self.T = np.exp(self.v)
        self.dv = dv
        self.wt = np.full(self.v.size, dv); self.wt[0] = self.wt[-1] = dv / 2

    def numerators(self, k1, k2, k3):
        """orientation tr[V1 G(q1) V2 G(q2) V3 G(q3)], q3 = l, q2 = l + k3, q1 = l + k3 + k2."""
        X = self.X
        p = np.array([k3 + k2, k3, np.zeros(4)])
        Pm = X @ p
        Delta = np.maximum(X @ np.einsum('ia,ia->i', p, p) - np.einsum('na,na->n', Pm, Pm), 1e-300)
        sv = p[None] - Pm[:, None]
        m = -1j
        S1, S2, S3 = (m * sl(sv[:, i]) for i in range(3))
        N0 = tr3(S1, S2, S3)
        lap = np.zeros_like(N0)
        for a in range(4):
            e = np.zeros(4); e[a] = 1.0
            for sg in (+1, -1):
                lap += tr3(*(m * sl(sv[:, i] + sg * e) for i in range(3)))
            lap -= 2 * N0
        one = np.broadcast_to(I4, S1.shape)
        N23 = tr3(S1, one, one)    # DD at chain positions 2,3
        N13 = tr3(one, S2, one)    # DD at 1,3
        N12 = tr3(one, one, S3)    # DD at 1,2
        return Delta, N0, 0.25 * lap, N12, N13, N23

    def tab(self, w):
        if not hasattr(self, '_tab'):
            self._tab = {}
        if w not in self._tab:
            self._tab.clear()
            X, T = self.X, self.T
            t = [X[:, i][:, None] * T[None, :] for i in range(3)]
            self._tab[w] = tables(w, *t)
        return self._tab[w]

    def orient(self, k1, k2, k3, G, w, cut=1e-14, KK=None, K2=None):
        Delta, N0, L2, N12, N13, N23 = self.numerators(k1, k2, k3)
        X, T, wt = self.X, self.T, self.wt
        m0, Pr = from_tables(G, self.tab(w), KK, K2)
        const = {0: np.zeros(1)}
        e = np.exp(-Delta[:, None] * T[None, :])
        em = e * m0
        # integrals over dT = T dv ; tails beyond T_max frozen (exponentially small)
        I0 = (em * T * wt).sum(1)
        K2 = G.sum() if K2 is None else K2
        # I1 = int dT m0 e / T : subtract 1 and add exact E1 cutoff piece when m0 -> 1 at T -> 0 (Khat = 0)
        if K2 == 0.0:
            I1 = ((em - e) * wt).sum(1) + exp1(cut * Delta)
        else:
            I1 = (em * wt).sum(1)
        J = {pq: (em * Pr[pq] * T * wt).sum(1) for pq in Pr}
        Wt = self.W[:, None, None, None]
        Gam = np.sum(Wt * (N0 * I0[:, None, None, None] + L2 * I1[:, None, None, None]
                           + N12 * J[(1, 2)][:, None, None, None] + N13 * J[(1, 3)][:, None, None, None]
                           + N23 * J[(2, 3)][:, None, None, None]), 0)
        cmax = max(np.abs(c).max() for c in const.values())
        return Gam / (32 * np.pi**2), cmax

    def full(self, k1, k2, k3, kh, w, cut=1e-14):
        kh = np.atleast_2d(np.asarray(kh, float))
        if kh.shape[0] != 3:
            kh = kh.T
        G = kh @ kh.T
        K = kh.sum(0)                     # Khat.khat_i and Khat^2 from vectors (exact zeros survive rounding)
        KK, K2 = kh @ K, K @ K
        Ga, c1 = self.orient(k1, k2, k3, G, w, cut, KK, K2)
        perm = [0, 2, 1]
        Gb, c2 = self.orient(k1, k3, k2, G[np.ix_(perm, perm)], w, cut, KK[perm], K2)
        return Ga + np.transpose(Gb, (0, 2, 1)), (Ga, np.transpose(Gb, (0, 2, 1))), max(c1, c2)


def epskk(a, b):
    return np.einsum('xyab,a,b->xy', EPS, a, b)


def fitc(M, a, b):
    E = epskk(a, b)
    c = np.sum(M * E) / np.sum(E * E)
    return c, np.linalg.norm(M - c * E) / (abs(c) * np.linalg.norm(E) + 1e-300)


def legdiv(G, k1, k2, k3):
    c1, r1 = fitc(np.einsum('m,mxy->xy', k1, G), k2, k3)
    c2, r2 = fitc(np.einsum('x,mxy->ym', k2, G), k3, k1)
    c3, r3 = fitc(np.einsum('y,mxy->mx', k3, G), k1, k2)
    return np.array([c1, c2, c3]), max(r1, r2, r3)


def fit_local(D, k2, k3):
    """fit D = eps^{mu nu rho sigma}(a k2 + b k3)_sigma (k1 = -k2-k3 eliminated); returns (a, b, resid)."""
    B2 = np.einsum('mxys,s->mxy', EPS, k2); B3 = np.einsum('mxys,s->mxy', EPS, k3)
    M = np.array([[np.sum(B2 * B2), np.sum(B2 * B3)], [np.sum(B3 * B2), np.sum(B3 * B3)]])
    ab = np.linalg.solve(M, [np.sum(D * B2), np.sum(D * B3)])
    res = np.linalg.norm(D - ab[0] * B2 - ab[1] * B3) / (np.linalg.norm(D) + 1e-300)
    return ab[0], ab[1], res
