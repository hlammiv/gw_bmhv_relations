"""refF8 common: referee's own N-insertion (N = 3, 4) odd amplitude of theory B, any number of transverse directions.

Imports nothing from calc/trackF4, calc/trackF5, calc/trackF6na (nor calc/refF6, refF7).

Transverse factors: derived here from the THERMAL WICK THEOREM (not BCH, not the worker's 'two fermion paths').
 One direction: H = eps (N_b + N_f), eps = 2 omega, DD = sqrt(eps)(psi^+ a + psi a^+), x = (a + a^+)/sqrt(eps),
 E(k) = exp(i k x).  Chain  Str[(-1)^F E1 Y1 h1 E2 Y2 h2 ... EN YN hN],  h_i = exp(-t_i H),  Y_i = 1 or DD.
 Reading left to right is decreasing imaginary time; (-1)^F makes the fermion periodic; the state is Gaussian:
   <a_i a+_j> = U_ij/(1-Q), <a+_i a_j> = (Q/U_ij)/(1-Q),  <psi_i psi+_j> = U_ij/(1-Q), <psi+_i psi_j> = -(Q/U_ij)/(1-Q)
 (i before j in the string, U_ij = prod of u_l = exp(-eps t_l) over the propagators between them, Q = prod u).
 E's act as linear sources: m0 = exp(-1/2 sum k_i k_j <x_i x_j>), and an a / a+ at slot p is shifted by
 s_p = <a_p>_J, sbar_p = <a+_p>_J.  Multi-insertions by Wick (fermion signs; k-independent Wick terms dropped
 because they sum to Str[(-1)^F H^m e^{-beta H}] = 0, checked in r0).
 n directions: m0 = prod; pairs = sum over directions; quartet = sum over (same direction) + (two directions with
 fermion reordering signs +,-,+ for pairings 12|34, 13|24, 14|23).  Checked against explicit Fock matrices in r0.

4D part: Schwinger/Feynman parameters, q_i = l + p_i with p_i = sum_{j>i} k_j (propagator i follows vertex i),
 Gaussian l with <l l> = 1/(2T); simplex rule = partition of unity x_i^P/sum x^P times Duffy collapse at vertex i
 (no barycentric subdivision).  The T integral is done in closed form at Khat = 0 and on a log-T trapezoid otherwise.
 Amplitude normalisation: A = (1/32 pi^2) int_simplex dx int dT T^{N-3} e^{-T Delta} sum_S m0 P_S <tr[g5 prod g^mu_i X_i]>,
 X_i = -i(s_i + l)-slash for propagators without DD, 1 for DD slots (convention of the F4/F5 referee codes).
"""
import numpy as np
import itertools
from scipy.special import roots_legendre

# ------------------------------------------------------------------ gammas (chiral basis, hermitian, Euclidean)
_s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
_Z2, _I2 = np.zeros((2, 2)), np.eye(2)
gam = np.array([np.block([[_Z2, -1j * sk], [1j * sk, _Z2]]) for sk in _s] + [np.block([[_Z2, _I2], [_I2, _Z2]])])
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]
EPS = np.zeros((4,) * 4)
for _p in itertools.permutations(range(4)):
    EPS[_p] = np.linalg.det(np.eye(4)[list(_p)])
I4 = np.eye(4, dtype=complex)
assert abs(np.trace(g5 @ gam[0] @ gam[1] @ gam[2] @ gam[3]) - 4) < 1e-12   # tr[g5 g g g g] = 4 eps


def sl(v):
    return np.einsum('...a,aij->...ij', v, gam)


# ------------------------------------------------------------------ simplex rule: partition of unity + Duffy
def simplex_rule(N, order, P=2):
    """nodes x (barycentric, N components) and weights for int over {x_i >= 0, sum x = 1} (volume 1/(N-1)!)."""
    g, wg = roots_legendre(order)
    g = 0.5 * (g + 1); wg = 0.5 * wg
    X, W = [], []
    for i in range(N):
        others = [j for j in range(N) if j != i]
        if N == 3:
            for r, wr in zip(g, wg):
                for u, wu in zip(g, wg):
                    x = np.zeros(3); x[i] = 1 - r; x[others[0]] = r * (1 - u); x[others[1]] = r * u
                    X.append(x); W.append(wr * wu * r * x[i]**P / np.sum(x**P))
        elif N == 4:
            for r, wr in zip(g, wg):
                for u, wu in zip(g, wg):
                    for v, wv in zip(g, wg):
                        x = np.zeros(4); x[i] = 1 - r
                        x[others[0]] = r * (1 - u); x[others[1]] = r * u * (1 - v); x[others[2]] = r * u * v
                        X.append(x); W.append(wr * wu * wv * r * r * u * x[i]**P / np.sum(x**P))
    return np.array(X), np.array(W)


# ------------------------------------------------------------------ transverse factors by thermal Wick
class Wick:
    """t: list of N arrays (same shape) of proper times; om: omega; kh: (N, n) transverse momenta."""
    def __init__(self, t, om, kh):
        self.N = N = len(t)
        self.e = e = 2.0 * om
        self.T = T = sum(t)
        self.omQ = -np.expm1(-e * T)
        cum = [0 * T]
        for i in range(N):
            cum.append(cum[-1] + t[i])
        self.cum = cum
        # U[i][j] (i<j): exp(-e (cum_j - cum_i));  Qc[i][j] = Q/U_ij = exp(-e (T - (cum_j - cum_i)))
        self.U = {}; self.Qc = {}
        for i in range(N):
            for j in range(i, N):
                d = cum[j] - cum[i]
                self.U[(i, j)] = np.exp(-e * d)
                self.Qc[(i, j)] = np.exp(-e * (T - d))
        dt = np.longdouble if np.asarray(T).dtype == np.longdouble else float
        self.kh = np.atleast_2d(np.asarray(kh, dt))
        self.n = self.kh.shape[1]

    def m0(self):
        return np.exp(self.logm0())

    def logm0(self):
        e, N, kh = self.e, self.N, self.kh
        K = kh.sum(0)
        K2 = K @ K
        G = kh @ kh.T
        c = -K2 * (2.0 - self.omQ) / (2 * e * self.omQ)          # -1/2 K^2 <xx>(0),  <xx>(0) = (1+Q)/(e(1-Q))
        for i in range(N):
            for j in range(i + 1, N):
                d = self.cum[j] - self.cum[i]
                c = c + G[i, j] * (-np.expm1(-e * d)) * (-np.expm1(-e * (self.T - d))) / (e * self.omQ)
        return c

    def shifts(self, a):
        """s_p = <a_p>_J, sb_p = <a+_p>_J in direction a."""
        e, N = self.e, self.N
        k = self.kh[:, a]
        pre = 1j / np.sqrt(e) / self.omQ
        s, sb = [], []
        for p in range(N):
            sp = 0; sbp = 0
            for j in range(N):
                if k[j] == 0:
                    continue
                if j <= p:     # E_j left of X_p: (x_j, a_p) ordered: <a+_j a_p> = Qc_jp, <a_j a+_p> = U_jp
                    sp = sp + k[j] * self.Qc[(j, p)]
                    sbp = sbp + k[j] * self.U[(j, p)]
                else:          # X_p left of E_j: <a_p a+_j> = U_pj, <a+_p a_j> = Qc_pj
                    sp = sp + k[j] * self.U[(p, j)]
                    sbp = sbp + k[j] * self.Qc[(p, j)]
            s.append(pre * sp); sb.append(pre * sbp)
        return s, sb

    def Cb(self, i, ti, j, tj):
        """ordered boson contraction, slot i < j, ti/tj in {'a','ad'}."""
        if ti == 'a' and tj == 'ad':
            return self.U[(i, j)] / self.omQ
        if ti == 'ad' and tj == 'a':
            return self.Qc[(i, j)] / self.omQ
        return 0.0

    def Cf(self, i, ti, j, tj):
        """ordered fermion contraction, slot i < j, ti/tj in {'p','pd'} (psi, psi+)."""
        if ti == 'p' and tj == 'pd':
            return self.U[(i, j)] / self.omQ
        if ti == 'pd' and tj == 'p':
            return -self.Qc[(i, j)] / self.omQ
        return 0.0

    def single_dir(self, a, slots, keep_k_indep=False):
        """<DD^{(a)}_{slots}> / m0 in one direction (slots increasing). Wick for fermions and bosons."""
        s, sb = self.shifts(a)
        m = len(slots)
        tot = 0
        for types in itertools.product((0, 1), repeat=m):     # 0: psi+ a ; 1: psi a+
            if sum(types) * 2 != m:
                continue
            fops = [('pd' if ty == 0 else 'p') for ty in types]
            bops = [('a' if ty == 0 else 'ad') for ty in types]
            # fermion Wick (all perfect matchings with sign)
            F = _pf(lambda x, y: self.Cf(slots[x], fops[x], slots[y], fops[y]), list(range(m)))
            # boson Wick with shifts: sum over partial matchings
            sh = [s[slots[x]] if bops[x] == 'a' else sb[slots[x]] for x in range(m)]
            B = _partial(lambda x, y: self.Cb(slots[x], bops[x], slots[y], bops[y]), sh, list(range(m)), keep_k_indep)
            tot = tot + F * B
        return self.e ** (m // 2) * tot

    def factors(self, keep_k_indep=False):
        """returns m0, dict pairs P[(p,q)], quartet P4 (N = 4 only); 0-based slot labels."""
        N, n = self.N, self.n
        m0 = self.m0()
        pairs_dir = {}
        for a in range(n):
            for (p, q) in itertools.combinations(range(N), 2):
                pairs_dir[(a, p, q)] = self.single_dir(a, (p, q), keep_k_indep)
        P = {(p, q): sum(pairs_dir[(a, p, q)] for a in range(n)) for (p, q) in itertools.combinations(range(N), 2)}
        P4 = None
        if N == 4:
            pair_sum = P[(0, 1)] * P[(2, 3)] - P[(0, 2)] * P[(1, 3)] + P[(0, 3)] * P[(1, 2)]
            same = 0
            for a in range(n):
                Qa = self.single_dir(a, (0, 1, 2, 3), keep_k_indep)
                pa = lambda p, q: pairs_dir[(a, p, q)]
                same = same + Qa - (pa(0, 1) * pa(2, 3) - pa(0, 2) * pa(1, 3) + pa(0, 3) * pa(1, 2))
            P4 = pair_sum + same
        return m0, P, P4


def _pf(C, idx):
    """sum over perfect matchings of idx (ordered list) with fermion sign; C(x, y) for x < y."""
    if not idx:
        return 1.0
    x = idx[0]; out = 0
    for k in range(1, len(idx)):
        y = idx[k]
        c = C(x, y)
        if isinstance(c, float) and c == 0.0:
            continue
        rest = idx[1:k] + idx[k + 1:]
        out = out + (-1) ** (k - 1) * c * _pf(C, rest)
    return out


def _partial(C, sh, idx, keep_k_indep):
    """bosonic: sum over partial matchings, unmatched get their shift. Drops the full-matching (k-independent)
    term unless keep_k_indep."""
    def rec(idx, nshift):
        if not idx:
            return 1.0 if (nshift > 0 or keep_k_indep) else 0.0
        x = idx[0]
        out = sh[x] * rec(idx[1:], nshift + 1)
        for k in range(1, len(idx)):
            y = idx[k]
            c = C(x, y)
            if isinstance(c, float) and c == 0.0:
                continue
            out = out + c * rec(idx[1:k] + idx[k + 1:], nshift)
        return out
    return rec(list(idx), 0)


# ------------------------------------------------------------------ Dirac numerators
_GX = np.concatenate([gam, I4[None]], 0)        # gamma_0..3 and the identity (index 4 = DD slot)
_TEXT = {}


def _text(N):
    """T[mu1, a1, ..., muN, aN] = tr[g5 g^mu1 GX^a1 ... g^muN GX^aN], a in 0..4 (4 = identity)."""
    if N not in _TEXT:
        M = g5.copy()[None]                      # (combos, 4, 4)
        for i in range(N):
            M = np.einsum('cij,mjk->cmik', M, gam).reshape(-1, 4, 4)
            M = np.einsum('cij,ajk->caik', M, _GX).reshape(-1, 4, 4)
        _TEXT[N] = np.einsum('cii->c', M).reshape((4, 5) * N)
    return _TEXT[N]


def _contract(N, s, content):
    """content: list per slot of 's' (contract with -i s_i), '1' (DD), or ('g', tag) (Wick pair with -i gamma)."""
    T = _text(N)
    idx = []
    for i in range(N):
        idx.append(slice(None))                   # mu index
        c = content[i]
        if c == '1':
            idx.append(4)
        else:
            idx.append(slice(0, 4))
    T = T[tuple(idx)]                             # remaining axes: mu_i always; a_i for non-DD slots
    # build einsum
    letters = 'abcdefghijklmnopqrstuvwxyz'
    mu = 'ABCD'[:N]
    sub = ''; ops = []; extra = []; li = 0
    pairs = {}
    for i in range(N):
        sub += mu[i]
        c = content[i]
        if c == '1':
            continue
        if c == 's':
            l = letters[li]; li += 1
            sub += l; extra.append(('n' + l, -1j * s[:, i]))
        else:
            tag = c[1]
            if tag not in pairs:
                pairs[tag] = letters[li]; li += 1
            sub += pairs[tag]
    spec = sub + ''.join(',' + e[0] for e in extra) + '->n' + mu
    fac = (-1j) ** (2 * len(pairs))
    if not extra:
        out = np.einsum(sub + '->' + mu, T) * fac
        return np.broadcast_to(out, (s.shape[0],) + out.shape)
    return fac * np.einsum(spec, T, *[e[1] for e in extra], optimize=True)


def numerators(N, s, which='all'):
    """s: (nodes, N, 4) shifted momenta.  Dirac tensors (nodes, 4^N):
    'N0' all -i s-slash; 'L2' sum over slot pairs paired (-i gamma)(-i gamma) (multiplies 1/(2T));
    'L4' (N = 4) double pairings (multiplies 1/(4T^2)); ('S', p, q, '0'/'L') DD at p, q; 'S4' all DD."""
    out = {}
    out['N0'] = _contract(N, s, ['s'] * N)
    L2 = 0
    for (i, j) in itertools.combinations(range(N), 2):
        L2 = L2 + _contract(N, s, [('g', 0) if k in (i, j) else 's' for k in range(N)])
    out['L2'] = L2
    if which == '4d':
        return out
    if N == 4:
        L4 = 0
        for pr in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
            c = [None] * 4
            for t, (a, b) in enumerate(pr):
                c[a] = c[b] = ('g', t)
            L4 = L4 + _contract(N, s, c)
        out['L4'] = L4
    for (p, q) in itertools.combinations(range(N), 2):
        rest = [k for k in range(N) if k not in (p, q)]
        out[('S', p, q, '0')] = _contract(N, s, ['1' if k in (p, q) else 's' for k in range(N)])
        if len(rest) == 2:
            out[('S', p, q, 'L')] = _contract(N, s, ['1' if k in (p, q) else ('g', 0) for k in range(N)])
    if N == 4:
        out['S4'] = _contract(N, s, ['1'] * 4)
    return out


# ------------------------------------------------------------------ the amplitude
class Amp:
    def __init__(self, N, order, P=2, vlo=-34.0, vhi=32.0, dv=0.08):
        self.N = N
        self.X, self.W = simplex_rule(N, order, P)
        self.v = np.arange(vlo, vhi + dv / 2, dv)
        self.Tg = np.exp(self.v)
        self.wt = np.full(self.v.size, dv); self.wt[0] = self.wt[-1] = dv / 2

    def kin(self, k):
        """k: (N, 4) incoming 4-momenta (sum 0). p_i = sum_{j>i} k_j."""
        N = self.N
        p = np.array([k[i + 1:].sum(0) for i in range(N)])
        Pm = self.X @ p
        Delta = self.X @ np.einsum('ia,ia->i', p, p) - np.einsum('na,na->n', Pm, Pm)
        s = p[None] - Pm[:, None]
        return Delta, s

    def __call__(self, k, kh=None, om=1.0, chunk=60, return_parts=False):
        """colour-ordered odd amplitude, legs in the order of k (vertex order of the trace)."""
        N = self.N
        k = np.asarray(k, float)
        Delta, s = self.kin(k)
        kh0 = kh is None or np.all(np.asarray(kh) == 0)
        out = 0
        nodes = len(self.W)
        for c0 in range(0, nodes, chunk):
            sl_ = slice(c0, c0 + chunk)
            num = numerators(N, s[sl_], '4d' if kh0 else 'all')
            D = Delta[sl_]; Wt = self.W[sl_]
            if kh0:
                if N == 4:
                    acc = num['N0'] / D[:, None, None, None, None]**2 + num['L2'] / (2 * D[:, None, None, None, None])
                else:
                    acc = num['N0'] / D[:, None, None, None] - 0.5 * np.log(D)[:, None, None, None] * num['L2']
                out = out + np.einsum('n,n...->...', Wt, acc)
                continue
            T = self.Tg[None, :]
            # transverse factors in extended precision (the quartet loses ~ s^-4 eps_mach in the scaling region)
            t = [(self.X[sl_, i][:, None] * T).astype(np.longdouble) for i in range(N)]
            w = Wick(t, om, np.asarray(kh, np.longdouble))
            m0, P, P4 = w.factors()
            m0 = m0.astype(complex)
            P = {pq: np.asarray(P[pq]).astype(complex) for pq in P}
            if P4 is not None:
                P4 = P4.astype(complex)
            e = np.exp(-D[:, None] * T) * m0
            pw = T ** (N - 3)
            wt = self.wt[None, :] * T       # dT = T dv
            def I(f):
                return (e * f * wt).sum(1)
            ex = (slice(None),) + (None,) * N
            acc = num['N0'] * I(pw)[ex] + num['L2'] * I(pw / (2 * T))[ex]
            if N == 4:
                acc = acc + num['L4'] * I(pw / (4 * T * T))[ex]
            for (p, q) in itertools.combinations(range(N), 2):
                acc = acc + num[('S', p, q, '0')] * I(pw * P[(p, q)])[ex]
                if ('S', p, q, 'L') in num:
                    acc = acc + num[('S', p, q, 'L')] * I(pw * P[(p, q)] / (2 * T))[ex]
            if N == 4:
                acc = acc + num['S4'] * I(pw * P4)[ex]
            out = out + np.einsum('n,n...->...', Wt, acc)
        return out / (32 * np.pi**2)


def wmap(v):
    v = np.atleast_2d(np.asarray(v, float))
    V = v.sum(0)
    return v @ V / (V @ V)
