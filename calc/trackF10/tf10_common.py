"""Track F10 (J1 leftovers): gamma5-odd one-loop amplitudes of theory B with TRANSVERSE polarizations.  Common code.

Conventions as calc/trackF4, F5, F6na: Euclidean, hermitian gammas, tr[g5 g_a g_b g_c g_d] = 4 eps_abcd,
D(q) = i qslash + DD, G(q) = (-i qslash + DD) int dt e^{-t(q^2+H)}, constraint g5 (-1)^F = +1; odd part of a loop =
(1/2) tr4[g5 ...] x Str[(-1)^F ...].  Bulk photon K = (k, khat), vertices
      V^mu = gamma^mu E(khat)          (4D polarization)
      V^a  = c_a E(khat)               (transverse polarization, c_a = psi_a^dag - psi_a),
Ward identity  k_mu V^mu + khat_a V^a = -i (D E - E D).

Colour-ordered amplitude, cyclic order (1..N), any polarizations:
   A = int d^4l/(2pi)^4 (1/2) tr4[g5 ...] Str[(-1)^F V1 G(l+r1) V2 G(l+r2) ... VN G(l+rN)],
   = 1/(32 pi^2) int d^{N-1}x int dT T^{N-3} e^{-T Delta} sum_S sum_L (-i)^{N-|S|} (2T)^{-|L|/2} tr4[...] m0 P_S.

New here (not in trackF4/5/6na): the transverse factors with c_a insertions,
   m0 P = Str[(-1)^F prod_i c_{a_i}^{v_i} E(khat_i) DD^{[i in S]} e^{-t_i H}],
evaluated NUMERICALLY for any N, any number of directions, any set of c's and DD's, by
   (i)   expanding DD = sum_b DD_b and factorizing the supertrace over directions with the graded (Koszul) sign,
   (ii)  per direction: the two fermion paths (DD = sqrt(2w)(psi^dag a + psi a^dag); c flips the form degree with
         sign +1 (0-form -> 1-form) or -1) and
   (iii) the boson trace by Wick's theorem for displaced thermal traces:
             Tr[prod e^{X_i} u_i^N]  = e^{Phi}/(1-Q),
             <a_p a^dag_q> = cyc(p->q)/(1-Q)   (cyc = product of u over the cyclic arc from slot p to slot q),
             <a_p>     = (i/sqrt(2w)) [Khat - sum_j khat_j (1 - cyc(p->j))]/(1-Q)     (cyc(p->p) = Q),
             <a^dag_q> = (i/sqrt(2w)) [Khat - sum_i khat_i (1 - cyc(i->q))]/(1-Q)     (cyc(q->q) = 1).
The all-4D-polarization amplitudes (v = 0) are taken from calc/trackF6na/tf6_common.py (analytically stabilized Gram
forms); the numeric evaluator reproduces them (u0) and adds the c-vertex factors, which are checked against explicit
Fock matrices at n = 1, 2 (u0).
"""
import itertools, os, sys
import numpy as np
_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, '..', 'trackF6na'))
import tf6_common as F6          # noqa: E402
from tf6_common import TT, EPS, rule, TGRID, DUG, box_r, _pairings   # noqa: E402,F401

LET = 'abcdefghijklmnop'

# ---------------------------------------------------------------- Khat = 0 snapping (fix after referee F12)
# The Gram forms (basis khat_1..khat_{N-1}, Khat) and the Wick terms <a>, <a^dag> carry coefficients up to 1/oQ^2 ~ 1/T^2
# multiplying Gram entries that contain Khat.  At Khat = 0 these must vanish EXACTLY: a rounding residue |Khat| ~ 1e-16
# (e.g. kh[0] + kh[2] + kh[1] != 0 in floating point although kh[0] + kh[1] + kh[2] == 0) is amplified to ~1e-16/T at
# T ~ e^-32 and moved k.Gamma of the planar Khat = 0 triangle by up to 4e-3 (cancelling in D_j).  At Khat != 0 the weight
# m0 ~ exp(-Khat^2/4w^2 T) removes small T and nothing is amplified.  KSNAP: relative threshold below which Khat is set
# to exactly 0 (set KSNAP = 0 to reproduce the unsnapped behaviour).
KSNAP = 1e-12


def khat_sum(kh):
    """Khat = sum_i khat_i, set exactly to 0 when |Khat| <= KSNAP max|khat_i| (rounding residue of a Khat = 0 set)."""
    kh = np.asarray(kh, float)
    K = kh.sum(0)
    if KSNAP > 0 and np.all(np.abs(K) <= KSNAP * max(np.abs(kh).max(), 1e-300)):
        K = np.zeros_like(K)
    return K


def _gram_basis_snapped(kh):
    kh = np.asarray(kh, float)
    B = np.vstack([kh[:-1], khat_sum(kh)[None]])
    return B @ B.T


F6.gram_basis = _gram_basis_snapped      # used by F6.transverse (v = 0 amplitudes); identical to F6's for Khat != 0


# ------------------------------------------------------------------------------------------------ transverse
class Arcs:
    """cyclic arcs of proper times.  t: list of N arrays.  arc(i, j) = t_i + ... + t_{j-1} (cyclic, 1-based slots);
    arc(i, i) = 0."""

    def __init__(self, t, w):
        self.t, self.w, self.N = t, w, len(t)
        self.T = sum(t)
        self.oQ = -np.expm1(-2 * w * self.T)
        self.Q = np.exp(-2 * w * self.T)
        self._arc = {}

    def arc(self, i, j):
        if i == j:
            return 0.0
        if (i, j) not in self._arc:
            s = 0.0
            m = i
            while m != j:
                s = s + self.t[m - 1]
                m = m % self.N + 1
            self._arc[(i, j)] = s
        return self._arc[(i, j)]

    def cyc(self, i, j):
        return np.exp(-2 * self.w * self.arc(i, j))

    def o(self, i, j):
        return -np.expm1(-2 * self.w * self.arc(i, j))


def log_m0(kh, A):
    """log Str[(-1)^F prod E(khat_i) e^{-t_i H}] (stable; Khat = exact sum)."""
    G = kh @ kh.T
    K = khat_sum(kh); K2 = K @ K
    e0 = -K2 * (1 + A.Q) / (4 * A.w * A.oQ)
    for i in range(1, A.N + 1):
        for j in range(i + 1, A.N + 1):
            if G[i - 1, j - 1] != 0:
                e0 = e0 + G[i - 1, j - 1] / (2 * A.w) * A.o(i, j) * A.o(j, i) / A.oQ
    return e0


def _lin(A, khb, Kb, slot, typ):
    """sqrt(2w) x linear Wick term of a ('a') or a^dag ('d') at slot (after E_slot), direction components khb."""
    s = 0.0
    for j in range(1, A.N + 1):
        if khb[j - 1] == 0:
            continue
        if typ == 'a':
            oo = A.oQ if j == slot else A.o(slot, j)
        else:
            oo = 0.0 if j == slot else A.o(j, slot)
        s = s + khb[j - 1] * oo
    return 1j * (Kb - s) / A.oQ


def _wick(A, khb, Kb, ops):
    """sum over partial a-a^dag matchings; ops: list of (slot, 'a'|'d') in chain order.  Includes (2w)^{#DD/2}
    normalization: every DD carries sqrt(2w)."""
    if not ops:
        return 1.0
    (s0, t0), rest = ops[0], ops[1:]
    # first op unpaired
    tot = _lin(A, khb, Kb, s0, t0) * _wick(A, khb, Kb, rest)
    for m, (s1, t1) in enumerate(rest):
        if t1 == t0:
            continue
        (p, q) = (s0, s1) if t0 == 'a' else (s1, s0)       # a at p, a^dag at q
        con = 2 * A.w * A.cyc(p, q) / A.oQ
        tot = tot + con * _wick(A, khb, Kb, rest[:m] + rest[m + 1:])
    return tot


def _dir_factor(A, khb, slots):
    """one direction, ratio to its E-only factor.  slots: dict slot -> string of odd ops in chain order within the
    slot ('c', 'D' or 'cD').  Returns array (or 0.0)."""
    nodd = sum(len(v) for v in slots.values())
    if nodd == 0:
        return 1.0
    if nodd % 2:
        return 0.0
    Kb = 0.0 if KSNAP > 0 and abs(khb.sum()) <= KSNAP * max(np.abs(khb).max(), 1e-300) else khb.sum()
    tot = 0.0
    for f0 in (0, 1):
        f = f0
        sign = (-1.0)**f0
        heat = 0.0
        ops = []
        for i in range(A.N, 0, -1):
            if f:
                heat = heat + A.t[i - 1]
            st = slots.get(i, '')
            if 'D' in st:
                ops.append((i, 'a' if f == 0 else 'd'))
                f ^= 1
            if 'c' in st:
                sign *= (1.0 if f == 0 else -1.0)
                f ^= 1
        assert f == f0
        ops = ops[::-1]                                     # chain order (left to right)
        tot = tot + sign * np.exp(-2 * A.w * heat) / A.oQ * _wick(A, khb, Kb, ops)
    return tot


def transverse_ratio(kh, A, pol, S):
    """P = Str[(-1)^F prod_i c_{pol_i} E_i DD^{[i in S]} e^{-t_i H}] / m0.  pol: list (None or direction index);
    S: tuple of DD slots (1-based).  kh: (N, d)."""
    N, d = kh.shape
    chain = []                                              # (slot, kind, dir or None)
    for i in range(1, N + 1):
        if pol[i - 1] is not None:
            chain.append((i, 'c', pol[i - 1]))
        if i in S:
            chain.append((i, 'D', None))
    if len(chain) % 2:
        return 0.0
    nD = [m for m, c in enumerate(chain) if c[1] == 'D']
    tot = 0.0
    for assign in itertools.product(range(d), repeat=len(nD)):
        dirs = [c[2] for c in chain]
        for m, b in zip(nD, assign):
            dirs[m] = b
        cnt = np.bincount(dirs, minlength=d)
        if np.any(cnt % 2):
            continue
        inv = sum(1 for x in range(len(dirs)) for y in range(x + 1, len(dirs)) if dirs[x] > dirs[y])
        val = (-1.0)**inv
        for b in range(d):
            slots = {}
            for (i, kind, _), db in zip(chain, dirs):
                if db == b:
                    slots[i] = slots.get(i, '') + kind
            fb = _dir_factor(A, kh[:, b], slots)
            if isinstance(fb, float) and fb == 0.0:
                val = 0.0
                break
            val = val * fb
        tot = tot + val
    return tot


# ------------------------------------------------------------------------------------------------ 4D traces
def trace_general(pol, Rr, L, pr, s):
    """sum over contracted l indices of tr[g5 prod_i (g^{mu_i} if pol_i is None) X_i], X_i = 1 (i not in Rr),
    sslash_i (Rr minus L), gamma_alpha (L, paired).  s: (n, N, 4).  Returns (n, 4,..,4) over the 4D-polarized legs
    (in leg order), or None if fewer than 4 gammas."""
    N = len(pol)
    n4 = [i for i in range(1, N + 1) if pol[i - 1] is None]
    m = len(n4) + len(Rr)
    if m < 4 or m % 2:
        return None
    T = TT[m]
    cnt = iter(LET[N:])
    pairlab = {}
    for (p, q) in pr:
        lab = next(cnt); pairlab[p] = lab; pairlab[q] = lab
    sub = []; vecs = []
    for i in range(1, N + 1):
        if pol[i - 1] is None:
            sub.append(LET[i - 1])
        if i in Rr:
            if i in pairlab:
                sub.append(pairlab[i])
            else:
                lab = next(cnt); sub.append(lab); vecs.append((lab, s[:, i - 1, :]))
    expr = ''.join(sub)
    outl = ''.join(LET[i - 1] for i in n4)
    if not vecs:
        res = np.einsum(expr + '->' + outl, T)
        return np.broadcast_to(res, (s.shape[0],) + res.shape)
    return np.einsum(','.join([expr] + ['Z' + v[0] for v in vecs]) + '->Z' + outl, T, *[v[1] for v in vecs],
                     optimize=True)


TSUB = 1          # use every TSUB-th point of the log-T grid (step 0.05 TSUB); trapezoid in ln T converges exponentially


def amp(r, kh, w, pol=None, order=None, chunk=400):
    """Colour-ordered odd amplitude, cyclic order (1..N).  r: (N,4) propagator momenta; kh: (N,d) transverse momenta;
    pol: list of N entries, None (4D polarization, a 4D index in the output) or a transverse direction index.
    Output: tensor with one 4D index per 4D-polarized leg, in leg order."""
    TG_, DU_ = TGRID[::TSUB], DUG * TSUB
    r = np.asarray(r, float); N = r.shape[0]
    kh = np.asarray(kh, float)
    if kh.ndim == 1:
        kh = kh[:, None]
    pol = [None] * N if pol is None else list(pol)
    v = sum(p is not None for p in pol)
    if v == 0:
        if TSUB == 1:
            return F6.amplitude(r, kh, w, order=order)
        sav = (F6.TGRID, F6.DUG)
        F6.TGRID, F6.DUG = TG_, DU_
        try:
            return F6.amplitude(r, kh, w, order=order)
        finally:
            F6.TGRID, F6.DUG = sav
    order = order or {3: 20, 4: 9}[N]
    XN, XW = rule(N - 1, order)
    n4 = N - v
    out = np.zeros((4,) * n4, complex)
    pos = list(range(1, N + 1))
    Tpow = TG_**(N - 3) * TG_
    for c0 in range(0, len(XW), chunk):
        xn, xw = XN[c0:c0 + chunk], XW[c0:c0 + chunk]
        R = xn @ r
        Delta = np.maximum(xn @ np.einsum('ia,ia->i', r, r) - np.einsum('na,na->n', R, R), 1e-300)
        s = r[None, :, :] - R[:, None, :]
        t = [xn[:, i][:, None] * TG_[None, :] for i in range(N)]
        A = Arcs(t, w)
        e = np.exp(-Delta[:, None] * TG_[None, :] + log_m0(kh, A))
        for sS in range(v % 2, N + 1, 2):
            for S in itertools.combinations(pos, sS):
                Rr = [p for p in pos if p not in S]
                if n4 + len(Rr) < 4:
                    continue
                todo = []
                for sL in range(0, len(Rr) + 1, 2):
                    for L in itertools.combinations(Rr, sL):
                        for pr in _pairings(L):
                            tr = trace_general(pol, Rr, L, pr, s)
                            if tr is None or np.abs(tr).max() < 1e-14:
                                continue
                            todo.append((sL // 2, tr))
                if not todo:
                    continue
                P = transverse_ratio(kh, A, pol, S)
                if isinstance(P, float) and P == 0.0:
                    continue
                f = e * P
                Ic = {}
                for nl, tr in todo:
                    if nl not in Ic:
                        Ic[nl] = (f * (Tpow * (2 * TG_)**(-nl))[None, :]).sum(1) * DU_
                    out += np.einsum('n,n...->...', xw * Ic[nl], tr) * (-1j)**len(Rr)
    return out / (32 * np.pi**2)


def amp_U(r, kh, w, leg, order=None, pol=None):
    """vector of amplitudes with leg `leg` (1-based) transversely polarized, a = 0..d-1; other legs as in pol."""
    kh = np.asarray(kh, float)
    if kh.ndim == 1:
        kh = kh[:, None]
    N = len(r)
    base = [None] * N if pol is None else list(pol)
    res = []
    for a in range(kh.shape[1]):
        p = list(base); p[leg - 1] = a
        res.append(amp(r, kh, w, pol=p, order=order))
    return np.array(res)


# ------------------------------------------------------------------------------------------------ triangle helpers
def epskk(a, b):
    return np.einsum('xyab,a,b->xy', EPS, a, b)


def coef(M, a, b):
    E = epskk(a, b); c = np.sum(M * E) / np.sum(E * E)
    return c, np.linalg.norm(M - c * E) / (abs(c) * np.linalg.norm(E) + 1e-300)


def tri_sum(ks, kh, w, order=20, U_leg=None):
    """abelian odd triangle = sum of the two orientations, indices (mu1, mu2, mu3).  If U_leg = j, also returns the list
    over transverse directions a of the amplitude with leg j transversely polarized (indices: remaining legs,
    ascending)."""
    kh = np.asarray(kh, float)
    if kh.ndim == 1:
        kh = kh[:, None]
    ka, kb_, kc = ks
    ra = box_r([ka, kb_, kc]); rb = box_r([ka, kc, kb_]); khb = kh[[0, 2, 1]]
    G = amp(ra, kh, w, order=order) + np.transpose(amp(rb, khb, w, order=order), (0, 2, 1))
    if U_leg is None:
        return G
    posb = {1: 0, 2: 2, 3: 1}
    Us = []
    for a in range(kh.shape[1]):
        pa = [None] * 3; pa[U_leg - 1] = a
        pb = [None] * 3; pb[posb[U_leg]] = a
        Ua = amp(ra, kh, w, pol=pa, order=order); Ub = amp(rb, khb, w, pol=pb, order=order)
        Us.append(Ua + (Ub.T if U_leg == 1 else Ub))
    return G, Us
