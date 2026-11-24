"""refF13: referee code for Track F11 (J1b).  Written from scratch; imports nothing from calc/track* or calc/ref*.

Model (as stated in the F4--F11 notes): colour-ordered odd amplitude, cyclic order 1..N,
  A = int d^4l/(2pi)^4 (1/2) tr4[g5 V_1 G(l+r_1) ... V_N G(l+r_N)] x Str[(-1)^F (transverse part)],
  G(q) = (-i qslash + DD) int dt e^{-t(q^2 + H)},  H = DD^2 = 2w sum_b (a_b^dag a_b + psi_b^dag psi_b),
  DD = sum_b sqrt(2w)(psi_b^dag a_b + psi_b a_b^dag),  V^mu = gamma^mu E(khat),  V^a = c_a E(khat),  c_a = psi_a^dag - psi_a,
  E(khat) = exp(i khat.x),  x_b = (a_b + a_b^dag)/sqrt(2w).

Representation of the transverse levels (different from the worker's closed 'cyc' Wick formulas):
  * fermions: explicit Fock-state paths over the 2^d Jordan-Wigner basis (state-by-state propagation, signs from JW
    ordering), e^{-t H_F} applied as e^{-2w t n_F(state)};
  * bosons: each direction's trace Tr[prod_i e^{kappa_i (a + a^dag)} B_i e^{-tau_i n}] is computed from the operator
    identity "move all e^{-tau n} to the right, combine exponentials of linear forms by BCH, use
    Tr[e^{A a^dag + B a} q^n] = exp(AB(1/2 + q/(1-q)))/(1-q)", which gives the bilinear kernel
        c(e,f) = e^{-arc(f -> e)}/(1-q)   (alpha source at event e, beta source at event f),   c(e,e) = coth/2,
    with the arc taken forward along the cyclic event order; a, a^dag insertions are source derivatives.  At Khat = 0
    the (sum kappa)^2/(1-q) part is dropped exactly and only bounded kernels d = (1 - e^{-arc})/(1-q) remain.
4D: own Dirac matrices (Dirac-type representation), trace tensors by explicit products, loop momentum Gaussian
moments by explicit pairings; Feynman parameters: partition of unity x_i^p/sum x^p with an apex-i conical map,
Gauss-Jacobi radial rule (weight rho^{N-2}) times a collapsed Gauss-Jacobi rule on the opposite face; proper time by
the trapezoid rule in u = ln T on [umin, umax] (x integrated at every T: the 'x before T' order).
"""
import itertools
from math import factorial
import numpy as np
from scipy.special import roots_jacobi

# ------------------------------------------------------------------ Dirac matrices (Dirac-type rep, hermitian, Euclidean)
_sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
_Z = np.zeros((2, 2), complex); _I = np.eye(2, dtype=complex)
GAM = np.array([np.block([[_Z, -1j * s], [1j * s, _Z]]) for s in _sig] + [np.block([[_I, _Z], [_Z, -_I]])])
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
for _a in range(4):
    assert np.allclose(GAM[_a], GAM[_a].conj().T)
    for _b in range(4):
        assert np.allclose(GAM[_a] @ GAM[_b] + GAM[_b] @ GAM[_a], 2 * (_a == _b) * np.eye(4))
EPS = np.zeros((4, 4, 4, 4))
for _p in itertools.permutations(range(4)):
    EPS[_p] = round(np.linalg.det(np.eye(4)[list(_p)]))

_TR = {}


def trg(m):
    """tr[g5 g^{i1} ... g^{im}] as a rank-m tensor (explicit matrix products)."""
    if m not in _TR:
        M = G5[None]
        for _ in range(m):
            M = np.einsum('fij,ajk->faik', M, GAM).reshape(-1, 4, 4)
        _TR[m] = np.einsum('fii->f', M).reshape((4,) * m)
    return _TR[m]


assert np.allclose(trg(4), 4 * EPS)
LET = 'abcdefghijklmnopqrstuvw'


def pairings(lst):
    lst = list(lst)
    if not lst:
        yield []
        return
    a = lst[0]
    for k in range(1, len(lst)):
        for rest in pairings(lst[1:k] + lst[k + 1:]):
            yield [(a, lst[k])] + rest


# ------------------------------------------------------------------ simplex rule
def _gj01(n, alpha, beta):
    """Gauss-Jacobi on [0,1] with weight (1-u)^alpha u^beta."""
    x, wt = roots_jacobi(n, alpha, beta)
    return 0.5 * (x + 1), wt / 2**(alpha + beta + 1)


def face_rule(k, n):
    """collapsed Gauss-Jacobi rule on the k-simplex {y >= 0, sum y <= 1} (k coords); returns barycentric (M, k+1), wts."""
    if k == 0:
        return np.ones((1, 1)), np.ones(1)
    us = []; ws = []
    for j in range(k):
        u, wt = _gj01(n, k - 1 - j, 0)
        us.append(u); ws.append(wt)
    G = np.meshgrid(*us, indexing='ij'); W = np.meshgrid(*ws, indexing='ij')
    U = [g.ravel() for g in G]; WW = np.prod([g.ravel() for g in W], axis=0)
    y = np.zeros((len(WW), k)); rem = np.ones(len(WW))
    for j in range(k):
        y[:, j] = rem * U[j]; rem = rem * (1 - U[j])
    bary = np.hstack([y, rem[:, None]])
    return bary, WW


def simplex_rule(N, n, p=2):
    """nodes x (M, N) on {x >= 0, sum x = 1}, weights for Lebesgue measure in N-1 coordinates (total 1/(N-1)!)."""
    rho, wr = _gj01(n, 0, N - 2)                       # weight rho^{N-2}
    fb, fw = face_rule(N - 2, n)
    X = []; Wt = []
    for i in range(N):
        oth = [j for j in range(N) if j != i]
        for a in range(len(rho)):
            x = np.zeros((len(fw), N))
            x[:, i] = 1 - rho[a]
            x[:, oth] = rho[a] * fb
            phi = x[:, i]**p / np.sum(x**p, axis=1)
            X.append(x); Wt.append(wr[a] * fw * phi)
    return np.vstack(X), np.concatenate(Wt)


def simplex_rule_bary(N, n, q=2):
    """barycentric subdivision (regions x_i = max): N! sub-simplices, apex at the original vertex (where Delta = 0);
    cone measure (N-1) rho^{N-2} d rho x uniform on the opposite face, rho = u^q with Gauss-Legendre in u (grading
    towards the apex), face by the collapsed Gauss-Jacobi rule.  Total weight 1/(N-1)!."""
    g, wg = roots_jacobi(n, 0, 0); g = 0.5 * (g + 1); wg = 0.5 * wg
    rho = g**q; wr = wg * q * g**(q - 1) * (N - 1) * rho**(N - 2)
    fb, fw = face_rule(N - 2, n)
    fw = fw / fw.sum()
    vol = 1.0 / factorial(N - 1) / factorial(N)
    E = np.eye(N)
    X = []; Wt = []
    for perm in itertools.permutations(range(N)):
        V = [E[list(perm[:k + 1])].mean(0) for k in range(N)]
        apex = V[0]; face = np.array(V[1:])                 # (N-1, N)
        zf = fb @ face                                      # points on the opposite face
        for a in range(n):
            X.append(apex[None] + rho[a] * (zf - apex[None])); Wt.append(vol * wr[a] * fw)
    return np.vstack(X), np.concatenate(Wt)


def _check_rule():
    for N in (3, 4):
        X, W = simplex_rule(N, 10)
        assert abs(W.sum() - 1 / factorial(N - 1)) < 1e-12, W.sum()
        # Dirichlet moment int x1^2 x2 x3^0 = 2! 1! / (N-1+3)!
        val = np.sum(W * X[:, 0]**2 * X[:, 1])
        assert abs(val - 2 / factorial(N - 1 + 3)) < 1e-6, (N, val)


# _check_rule()


# ------------------------------------------------------------------ fermions: JW basis paths
def f_apply(state, b, typ):
    """psi_b^dag ('+') or psi_b ('-') on basis state (bitmask).  Returns (new_state, sign) or None."""
    occ = (state >> b) & 1
    sign = -1.0 if bin(state & ((1 << b) - 1)).count('1') % 2 else 1.0
    if typ == '+':
        if occ:
            return None
        return state | (1 << b), sign
    if not occ:
        return None
    return state & ~(1 << b), sign


def fermion_trace_fact(slot_ops, tau, d):
    """same as fermion_trace, factorized over directions (Koszul sign of sorting the odd operators by direction),
    each single-mode supertrace (two paths) combined with expm1 (no cancellation at small tau)."""
    N = len(slot_ops)
    chain = [(i, b, typ) for i in range(N) for (b, typ) in slot_ops[i]]
    inv = sum(1 for x in range(len(chain)) for y in range(x + 1, len(chain)) if chain[x][1] > chain[y][1])
    tot = (-1.0)**inv
    for b in range(d):
        ops = [[typ for (bb, typ) in slot_ops[i] if bb == b] for i in range(N)]
        paths = []
        for s in (0, 1):
            st = s; ok = True; ex = []
            for i in range(N - 1, -1, -1):
                if st:
                    ex.append(i)
                for typ in reversed(ops[i]):
                    if (typ == '+' and st) or (typ == '-' and not st):
                        ok = False; break
                    st = 1 - st
                if not ok:
                    break
            if ok and st == s:
                paths.append((s, ex))
        if not paths:
            return 0.0
        def A(ex):
            a = 0.0
            for i in ex:
                a = a + tau[i]
            return a
        if len(paths) == 1:
            s, ex = paths[0]
            a = A(ex)
            f = (-1.0)**s * (np.exp(-a) if not isinstance(a, float) else 1.0)
        else:
            a0, a1 = A(paths[0][1]), A(paths[1][1])       # value e^{-a0} - e^{-a1}
            f = -np.exp(-a0) * np.expm1(-(a1 - a0))
        tot = tot * f
    return tot


def fermion_trace(slot_ops, tau, d):
    """Str_F[(-1)^F prod_i (O_i e^{-tau_i n_F})], slot_ops[i] = list of (b, typ) in operator order within slot i.
    tau: list of arrays.  Returns array."""
    N = len(slot_ops)
    tot = 0.0
    for s in range(2**d):
        st = s; sign = 1.0; Fs = []
        ok = True
        for i in range(N - 1, -1, -1):
            Fs.append((i, bin(st).count('1')))              # e^{-tau_i n_F} acts on the current state
            for (b, typ) in reversed(slot_ops[i]):
                r = f_apply(st, b, typ)
                if r is None:
                    ok = False; break
                st, sg = r; sign *= sg
            if not ok:
                break
        if not ok or st != s:
            continue
        ex = 0.0
        for i, nf in Fs:
            if nf:
                ex = ex + nf * tau[i]
        val = sign * (-1.0)**bin(s).count('1') * np.exp(-ex) if not isinstance(ex, float) else \
            sign * (-1.0)**bin(s).count('1') * np.ones_like(tau[0])
        tot = tot + val
    return tot


FTRACE = fermion_trace_fact


# ------------------------------------------------------------------ bosons: one direction
def boson_factor(events, tau, Kzero):
    """events: list (in operator order) of (slot, kind, kappa), kind 'E' (kappa = i khat/sqrt(2w)), 'a' or 'd' (a^dag).
    Tr_B[prod (...) e^{-tau_slot n}] (full value, not a ratio).  Kzero: drop the (sum kappa)^2 part (exact Khat = 0)."""
    N = len(tau)
    ttot = sum(tau)
    omq = -np.expm1(-ttot)

    def arc(e, f):
        (se, _, _), (sf, _, _) = events[e], events[f]
        if e > f:
            s = 0.0
            for m in range(sf, se):
                s = s + tau[m]
            return s
        # e before f
        s = 0.0
        for m in list(range(0, se)) + list(range(sf, N)):
            s = s + tau[m]
        if se == sf:
            s = ttot
        return s

    def dk(e, f):
        if e == f:
            return 0.5
        a = arc(e, f)
        return (-np.expm1(-a) if not isinstance(a, float) else (0.0 if a == 0.0 else -np.expm1(-a))) / omq

    def ck(e, f):
        a = arc(e, f)
        return np.exp(-a) / omq if not isinstance(a, float) or a != 0.0 else 1.0 / omq

    Eev = [e for e, ev in enumerate(events) if ev[1] == 'E']
    ksum = sum(events[e][2] for e in Eev) if Eev else 0.0
    Phi = 0.0
    if not Kzero and Eev:
        Phi = ksum**2 / omq
    for e in Eev:
        for f in Eev:
            Phi = Phi - events[e][2] * events[f][2] * dk(e, f)
    ins = [e for e, ev in enumerate(events) if ev[1] != 'E']
    sing = {}
    for p in ins:
        L = (ksum / omq) if (not Kzero and Eev) else 0.0
        for e in Eev:
            L = L - events[e][2] * (dk(e, p) if events[p][1] == 'a' else dk(p, e))
        sing[p] = L

    def wick(lst):
        if not lst:
            return 1.0
        p, rest = lst[0], lst[1:]
        tot = sing[p] * wick(rest)
        for k, q in enumerate(rest):
            kp, kq = events[p][1], events[q][1]
            if kp == kq:
                continue
            pa, pb = (p, q) if kp == 'd' else (q, p)            # alpha at a^dag event, beta at a event
            tot = tot + ck(pa, pb) * wick(rest[:k] + rest[k + 1:])
        return tot

    return np.exp(Phi) / omq * wick(ins)


def transverse(t, kh, w, pol, S, Kzero):
    """Str[(-1)^F prod_i c_{pol_i}^{[pol_i]} E(kh_i) DD^{[i in S]} e^{-t_i H}].  t: list of N arrays; S: set of 0-based
    slots; pol: list of None / direction."""
    N, d = kh.shape
    tau = [2 * w * ti for ti in t]
    opts = []                                               # per chain element: list of (slot, b, ftyp, btyp, coef)
    for i in range(N):
        if pol[i] is not None:
            opts.append([(i, pol[i], '+', None, 1.0), (i, pol[i], '-', None, -1.0)])
        if i in S:
            opts.append([(i, b, ft, bt, 1.0) for b in range(d) for (ft, bt) in (('+', 'a'), ('-', 'd'))])
    kap = 1j * kh / np.sqrt(2 * w)
    tot = 0.0
    cache = {}
    for word in itertools.product(*opts):
        # each direction needs as many psi^dag as psi
        bal = np.zeros(d, int)
        for o in word:
            bal[o[1]] += 1 if o[2] == '+' else -1
        if np.any(bal):
            continue
        slot_ops = [[] for _ in range(N)]
        for o in word:
            slot_ops[o[0]].append((o[1], o[2]))
        F = FTRACE(slot_ops, tau, d)
        if isinstance(F, float) and F == 0.0:
            continue
        val = np.prod([o[4] for o in word]) * F
        for b in range(d):
            ev = []
            for i in range(N):
                if kh[i, b] != 0:
                    ev.append((i, 'E', kap[i, b]))
                for o in word:
                    if o[0] == i and o[3] is not None and o[1] == b:
                        ev.append((i, o[3], None))
            key = (b, tuple((e[0], e[1]) for e in ev))
            if key not in cache:
                cache[key] = boson_factor(ev, tau, Kzero[b])
            val = val * cache[key]
        tot = tot + val
    return tot * (2 * w)**(len(S) / 2)


def transverse_fact(t, kh, w, pol, S, Kzero):
    """same as transverse_words, organized as sum over direction assignments (Koszul sign) of products of
    per-direction sums over psi/psi^dag types; the large boson-fermion cancellations happen inside each direction."""
    N, d = kh.shape
    tau = [2 * w * ti for ti in t]
    chain = []
    for i in range(N):
        if pol[i] is not None:
            chain.append((i, 'c', pol[i]))
        if i in S:
            chain.append((i, 'D', None))
    kap = 1j * kh / np.sqrt(2 * w)
    dpos = [m for m, c in enumerate(chain) if c[1] == 'D']
    cache = {}

    def dir_sum(b, elems):
        """elems: list of (slot, kind) in chain order, all in direction b."""
        key = (b, tuple(elems))
        if key in cache:
            return cache[key]
        tot = 0.0
        opts = []
        for (i, kind) in elems:
            if kind == 'c':
                opts.append([(i, '+', None, 1.0), (i, '-', None, -1.0)])
            else:
                opts.append([(i, '+', 'a', 1.0), (i, '-', 'd', 1.0)])
        for word in itertools.product(*opts):
            if sum(1 if o[1] == '+' else -1 for o in word):
                continue
            slot_ops = [[] for _ in range(N)]
            for o in word:
                slot_ops[o[0]].append((0, o[1]))
            F = fermion_trace_fact(slot_ops, tau, 1)
            if isinstance(F, float) and F == 0.0:
                continue
            ev = []
            for i in range(N):
                if kh[i, b] != 0:
                    ev.append((i, 'E', kap[i, b]))
                for o in word:
                    if o[0] == i and o[2] is not None:
                        ev.append((i, o[2], None))
            tot = tot + np.prod([o[3] for o in word]) * F * boson_factor(ev, tau, Kzero[b])
        cache[key] = tot
        return tot

    total = 0.0
    for assign in itertools.product(range(d), repeat=len(dpos)):
        dirs = [c[2] for c in chain]
        for m, b in zip(dpos, assign):
            dirs[m] = b
        if np.any(np.bincount(dirs, minlength=d) % 2):
            continue
        inv = sum(1 for x in range(len(dirs)) for y in range(x + 1, len(dirs)) if dirs[x] > dirs[y])
        val = (-1.0)**inv
        for b in range(d):
            elems = [(c[0], c[1]) for c, db in zip(chain, dirs) if db == b]
            f = dir_sum(b, elems)
            if isinstance(f, float) and f == 0.0:
                val = 0.0; break
            val = val * f
        total = total + val
    return total * (2 * w)**(len(S) / 2)


transverse_words = transverse
transverse = transverse_fact


# ------------------------------------------------------------------ amplitude
def amp(r, kh, w, pol=None, n=8, umin=-16.0, umax=22.0, du=0.1, chunk=64, p=2, subtract=None, rule='bary', q=2):
    r = np.asarray(r, float); N = r.shape[0]
    kh = np.asarray(kh, float)
    if kh.ndim == 1:
        kh = kh[:, None]
    d = kh.shape[1]
    pol = [None] * N if pol is None else list(pol)
    K = kh.sum(0)
    scale = max(np.abs(kh).max(), 1e-300)
    Kzero = [abs(K[b]) <= 1e-12 * scale for b in range(d)]
    allzero = all(Kzero)
    if subtract is None:
        subtract = (N == 3 and allzero and all(q is None for q in pol))
    X, Wx = simplex_rule_bary(N, n, q) if rule == 'bary' else simplex_rule(N, n, p)
    u = np.arange(umin, umax + 1e-9, du); T = np.exp(u)
    n4 = [i for i in range(N) if pol[i] is None]
    vpar = (N - len(n4)) % 2
    out = np.zeros((4,) * len(n4), complex)
    Slist = [frozenset(S) for m in range(N + 1) for S in itertools.combinations(range(N), m) if m % 2 == vpar]
    # trace structures per S
    struct = {}
    for S in Slist:
        R = [i for i in range(N) if i not in S]
        m = len(n4) + len(R)
        if m < 4 or m % 2:
            continue
        lst = []
        for q in range(0, len(R) + 1, 2):
            for Lq in itertools.combinations(R, q):
                for pr in pairings(Lq):
                    lst.append((q // 2, Lq, pr))
        struct[S] = (R, lst)
    for c0 in range(0, len(Wx), chunk):
        x = X[c0:c0 + chunk]; wx = Wx[c0:c0 + chunk]; nx = len(wx)
        Rv = x @ r
        Delta = np.maximum(x @ np.sum(r * r, 1) - np.sum(Rv * Rv, 1), 0.0)
        s = r[None, :, :] - Rv[:, None, :]
        t = [x[:, i][:, None] * T[None, :] for i in range(N)]
        base = np.exp(-Delta[:, None] * T[None, :]) * (T**(N - 2))[None, :] * du
        for S, (R, lst) in struct.items():
            TF = transverse(t, kh, w, pol, S, Kzero)
            if isinstance(TF, float) and TF == 0.0:
                continue
            Ic = {}
            for (nl, Lq, pr) in lst:
                if nl not in Ic:
                    f = base * TF * (2 * T[None, :])**(-nl)
                    if subtract and not S and nl == 1:
                        f = f - np.exp(-T)[None, :] * (T**(N - 2))[None, :] * du * (2 * T[None, :])**(-1)
                    Ic[nl] = f.sum(1)
                # trace tensor
                lab = {}
                it = iter(LET[len(n4):])
                for (a_, b_) in pr:
                    l_ = next(it); lab[a_] = l_; lab[b_] = l_
                free = [i for i in R if i not in Lq]
                for i in free:
                    lab[i] = next(it)
                sub = ''
                for i in range(N):
                    if pol[i] is None:
                        sub += LET[n4.index(i)]
                    if i in R:
                        sub += lab[i]
                m = len(sub)
                outl = LET[:len(n4)]
                ops = [sub, 'Z'] + ['Z' + lab[i] for i in free]
                args = [trg(m), wx * Ic[nl]] + [s[:, i, :] for i in free]
                out += np.einsum(','.join(ops) + '->' + outl, *args, optimize=True) * (-1j)**len(R)
    return out / (32 * np.pi**2)


def legs_r(ks):
    return -np.cumsum(np.asarray(ks, float), axis=0)


def epsv(k):
    return np.einsum('xyza,a->xyz', EPS, k)


def fit_eps(M, ks):
    B = np.array([epsv(k).ravel() for k in ks]).T.astype(complex)
    c, *_ = np.linalg.lstsq(B, M.ravel(), rcond=None)
    return c, np.linalg.norm(M.ravel() - B @ c) / (np.linalg.norm(M.ravel()) + 1e-300)
