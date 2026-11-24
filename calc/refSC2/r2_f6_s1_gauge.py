"""refSC2 r2: independent check of one (1-xi) entry of Track M5 / SC2 F6: the S1 soft region of the two-loop
BMHV gamma5-odd three-photon function.  No import of trackM5, refM5 or trackSC2 code.

Method (different from both existing codes, which use frame decompositions + hat/bar moment tables + FORM):
  * Euclidean, right-handed loop, BMHV: every numerator is 4-dimensional (P_R Pslash P_L = P_R Pbar-slash),
    denominators d-dimensional.  Trace Tr[g5 ...] with explicit 4x4 matrices, all Lorentz sums done
    componentwise with explicit p = e4, q = s e1 (q perp p; also a second direction as a check).
  * Loop integrals: one-loop massless tensor formula derived by Schwinger parameters,
      int d^dl l^{m1..mN} / [(l^2)^a ((l-P)^2)^b] = sum_k C_k(a,b,N) {g^k P^{N-2k}}_sym (P^2)^{d/2+k-a-b},
      C_k = 2^-k G(a+b-d/2-k) G(d/2+k-b) G(d/2-a+N-k) / [G(a) G(b) G(d-a-b+N)]   (pi^{d/2} dropped),
    applied in d dimensions and then restricted to 4-dimensional indices (g -> 4-dim delta), which is exactly
    what a bar numerator needs.  No hat moments are used anywhere.
  * S1 (two loops): the two fermion lines at the q vertex E2 soft (k, k+q exact), all other lines and the photon
    hard with soft momenta set to zero (leading power).  The integral factorizes: hard one-loop in l times soft
    one-loop in k.  Orderings with a hard line carrying no hard momentum are not S1 regions (4 of 12).
  * Photon (Euclidean): [delta - (1-xi) r r / r^2] / r^2.  Feynman part: gamma_a (x) gamma_a; coefficient of (1-xi):
    - rbar-slash (x) rbar-slash / r^2.
Tests (all ratios: one overall constant per loop order drops out):
  (i)  one loop: S1/H0 = -s^2/2   (Track M5 / refM5: H0 = 4/3, S1 = (2/3) qq, qq = -s^2).
  (ii) two loops, S1: [(1-xi) coefficient] / [Feynman part] = (-1/9)/(-4/3) = 1/12  (the claim under test),
       and each part pole-free.
"""
import itertools, sys
import numpy as np
import sympy as sp

ep = sp.Symbol('ep')
d = 4 - 2 * ep
# ---- Euclidean hermitian gammas, g5 = g1 g2 g3 g4 ----
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
GAM = np.array([np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (sx, sy, sz)] + [np.block([[Z2, I2], [I2, Z2]])])
for a in range(4):
    for b in range(4):
        assert np.allclose(GAM[a] @ GAM[b] + GAM[b] @ GAM[a], 2 * (a == b) * np.eye(4))
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
EPS = np.zeros((4,) * 4)
for perm in itertools.permutations(range(4)):
    EPS[perm] = np.linalg.det(np.eye(4)[list(perm)])
def sl(v): return np.einsum('m,mab->ab', np.asarray(v, complex), GAM)

# ---- tensor structures {g^k P^{N-2k}}_sym as 4^N arrays ----
def pairings(idx, k):
    """all ways to choose k disjoint pairs from idx (list), returning (pairs, rest)"""
    if k == 0:
        yield [], list(idx); return
    if len(idx) < 2 * k: return
    first, rest = idx[0], idx[1:]
    # first is paired
    for j in range(len(rest)):
        for pr, rem in pairings(rest[:j] + rest[j + 1:], k - 1):
            yield [(first, rest[j])] + pr, rem
    # first unpaired
    for pr, rem in pairings(rest, k):
        yield pr, [first] + rem
_SC = {}
def struct(N, k, P):
    key = (N, k, tuple(P))
    if key in _SC: return _SC[key]
    T = np.zeros((4,) * N)
    for idx in itertools.product(range(4), repeat=N):
        v = 0.0
        for pr, rem in pairings(list(range(N)), k):
            t = 1.0
            for (i, j) in pr: t *= (idx[i] == idx[j])
            if t == 0: continue
            for i in rem: t *= P[idx[i]]
            v += t
        T[idx] = v
    _SC[key] = T
    return T if N else np.array(T)

_CC = {}
def Ck(a, b, N, k, order=3):
    key = (a, b, N, k)
    if key not in _CC:
        e = (2**-k * sp.gamma(a + b - d / 2 - k) * sp.gamma(d / 2 + k - b) * sp.gamma(d / 2 - a + N - k)
             / (sp.gamma(a) * sp.gamma(b) * sp.gamma(d - a - b + N)))
        s = sp.series(e, ep, 0, order).removeO()
        _CC[key] = {i: complex(sp.N(s.coeff(ep, i), 30)) for i in range(-3, order)}
    return _CC[key]
def tensor_integral(a, b, N, P):
    """list of (Laurent dict, 4^N array); (P^2) = 1 assumed for every P used here."""
    out = []
    if b == 0:
        raise ValueError("scaleless")
    for k in range(N // 2 + 1):
        out.append((Ck(a, b, N, k), struct(N, k, P)))
    return out
def lmul(A, B):
    C = {}
    for i, x in A.items():
        for j, y in B.items():
            C[i + j] = C.get(i + j, 0) + x * y
    return C

# ---- trace tensor: string of factors, each a 4x4 matrix or a placeholder 'L'/'K' (slash of loop vector) ----
def trace_tensor(factors):
    """returns array over (L indices..., K indices...) of Tr[g5 * product]"""
    M = np.eye(4, dtype=complex)[None]   # shape (1,4,4) with flattened index axis
    shapeL, shapeK = 0, 0
    order = []
    for f in factors:
        if isinstance(f, str):
            M = np.einsum('xab,mbc->xmac', M, GAM).reshape(-1, 4, 4)
            order.append(f)
        else:
            M = M @ f
    tr = np.einsum('ab,xba->x', G5, M)
    nL = order.count('L'); nK = order.count('K')
    tr = tr.reshape((4,) * len(order)) if order else tr.reshape(())
    # move axes: L's first, then K's (in order of appearance)
    posL = [i for i, o in enumerate(order) if o == 'L']; posK = [i for i, o in enumerate(order) if o == 'K']
    if order: tr = np.transpose(tr, posL + posK)
    return tr, nL, nK

def contract(tr, nL, nK, hard, soft):
    """sum over tensor terms: Laurent dict"""
    tot = {}
    for ch, Th in hard:
        for cs, Ts in soft:
            if nL + nK == 0:
                v = complex(tr)
            else:
                T = np.multiply.outer(Th, Ts) if (nL and nK) else (Th if nL else Ts)
                v = complex(np.sum(tr * T))
            if v == 0: continue
            for i, x in lmul(ch, cs).items():
                tot[i] = tot.get(i, 0) + x * v
    return tot
def addL(A, B, c=1):
    for i, x in B.items(): A[i] = A.get(i, 0) + c * x

# ---- kinematics ----
p = np.array([0, 0, 0, 1.0])
def run(qvec, verbose=False):
    q = np.asarray(qvec, float)
    s2 = q @ q
    Gram = (p @ p) * s2 - (p @ q)**2
    # E1 / E3 projection weights: eps_{m1 m3 a b} p^a q^b
    W = np.einsum('mnab,a,b->mn', EPS, p, q)
    pairs13 = [(m1, m3, W[m1, m3]) for m1 in range(4) for m3 in range(4) if abs(W[m1, m3]) > 1e-14]
    res = {}
    # ---------- one loop ----------
    for region in ('H0', 'S1'):
        tot = {}
        for seq in (['E2', 'E1', 'E3'], ['E2', 'E3', 'E1']):
            Q = {'E1': p, 'E3': -p, 'E2': 0 * p}
            for m1, m3, w in pairs13:
                V = {'E2': sl(q), 'E1': GAM[m1], 'E3': GAM[m3]}
                if region == 'H0':
                    # P0 = l, P1 = l - Q[c1], P2 = l (q -> 0 in lines; q explicit at E2 and in eps)
                    P1c = -Q[seq[1]]
                    # numerators: lslash, (l + P1c)slash, lslash ; denominators (l^2)^2 (l + P1c)^2 -> P' = -P1c
                    Pp = -P1c
                    for c1 in (0, 1):
                        f = [V['E2'], 'L', V[seq[1]], ('L' if c1 == 0 else sl(P1c)), V[seq[2]], 'L']
                        tr, nL, nK = trace_tensor(f)
                        hard = tensor_integral(2, 1, nL, Pp)
                        addL(tot, contract(tr, nL, nK, hard, [({0: 1}, np.array(1.0))]), w)
                else:
                    # P0 = k (soft), P2 = k + q (soft), P1 = -Q[c1] (tree, P^2 = 1)
                    P1 = -Q[seq[1]]
                    for c2 in (0, 1):
                        f = [V['E2'], 'K', V[seq[1]], sl(P1), V[seq[2]], ('K' if c2 == 0 else sl(q))]
                        tr, nL, nK = trace_tensor(f)
                        # (k - P')^2 with P' = -q; structures built with the unit vector; scale factor
                        # |q|^(N-2k) (q^2)^(k + d/2 - 2) -> |q|^N (q^2)^(-ep), the last factor common to all S1 terms
                        soft = [(c, T * np.sqrt(s2)**nK) for c, T in tensor_integral(1, 1, nK, -q / np.sqrt(s2))]
                        addL(tot, contract(tr, nL, nK, [({0: 1}, np.array(1.0))], soft), w)
        res[('1L', region)] = {i: x / Gram for i, x in tot.items()}
    # ---------- two loops, S1 ----------
    Qh = {'E1': p, 'E3': -p, 'Pa': 'mr', 'Pb': 'pr'}
    for part in ('F', 'G'):
        tot = {}
        nvalid = 0
        for perm in itertools.permutations(['E1', 'E3', 'Pa', 'Pb']):
            seq = ['E2'] + list(perm)
            # hard momenta of lines 1..3: P_i = P_{i-1} - Q_i  as (sigma, tau): sigma*r + tau*p
            sig, tau = 0, 0
            lines = []
            for c in seq[1:4]:
                if c == 'E1': tau -= 1
                elif c == 'E3': tau += 1
                elif c == 'Pa': sig += 1      # Q_Pa = -r
                elif c == 'Pb': sig -= 1      # Q_Pb = +r
                lines.append((sig, tau))
            # last vertex closes to 0
            if any(s_ == 0 and t_ == 0 for s_, t_ in lines): continue
            if all(s_ == 0 for s_, t_ in lines): continue
            nvalid += 1
            sgn = [s_ for s_, t_ in lines if s_ != 0]
            assert len(set(sgn)) == 1
            sg = sgn[0]
            offs = set(sg * t_ for s_, t_ in lines if s_ != 0)    # (sg r + t p)^2 = (r + sg t p)^2
            offs.discard(0)
            assert len(offs) <= 1
            off = offs.pop() if offs else 0
            # denominators: photon r^2 and l-lines (r + off p)^2 -> P' = -off p
            a = 1 + sum(1 for s_, t_ in lines if s_ != 0 and sg * t_ == 0)
            b = sum(1 for s_, t_ in lines if s_ != 0 and sg * t_ != 0)
            if part == 'G': a += 1
            Pp = -off * p
            if b == 0:
                # all l-lines at offset 0: scaleless
                continue
            # numerator options per hard line
            opts = []
            for s_, t_ in lines:
                o = []
                if s_ != 0: o.append(('L', s_))                    # sigma * rbar-slash
                if t_ != 0: o.append((sl(t_ * p), 1))
                opts.append(o)
            # tree-line denominators: (t p)^2 = 1
            for m1, m3, w in pairs13:
                photon = [(GAM[al], GAM[al], 1.0) for al in range(4)] if part == 'F' else [('L', 'L', -1.0)]
                for (pa, pb, wp) in photon:
                    V = {'E1': GAM[m1], 'E3': GAM[m3], 'Pa': pa, 'Pb': pb}
                    for choice in itertools.product(*opts):
                        for c4 in (0, 1):
                            f = [sl(q), 'K']
                            coef = w * wp
                            for c, (num, cf) in zip(seq[1:4], choice):
                                f.append(V[c]); f.append(num); coef *= cf
                            f.append(V[seq[4]]); f.append('K' if c4 == 0 else sl(q))
                            tr, nL, nK = trace_tensor(f)
                            hard = tensor_integral(a, b, nL, Pp)
                            soft = [(c, T * np.sqrt(s2)**nK) for c, T in tensor_integral(1, 1, nK, -q / np.sqrt(s2))]
                            addL(tot, contract(tr, nL, nK, hard, soft), coef)
        res[('2L', part)] = {i: x / Gram for i, x in tot.items()}
        res[('2L', part, 'n')] = nvalid
    return res

def show(Ld):
    return '  '.join(f"ep^{i}: {Ld[i].real:+.10f}{Ld[i].imag:+.1e}i" for i in sorted(Ld) if abs(Ld[i]) > 1e-9) or '0'

ok = True
for qv in ([1.0, 0, 0, 0], [0.6, 0.0, 0.8, 0.0], [0.0, 0.5, 0.0, 0.0]):
    r = run(qv)
    s2 = float(np.dot(qv, qv))
    print(f"q = {qv}  (s^2 = {s2})")
    for key in (('1L', 'H0'), ('1L', 'S1'), ('2L', 'F'), ('2L', 'G')):
        print(f"   {key}: {show(r[key])}")
    h0 = r[('1L', 'H0')][0]; s1 = r[('1L', 'S1')][0]
    F0 = r[('2L', 'F')]; G0 = r[('2L', 'G')]
    rat1 = (s1 / h0).real / s2
    ratio = (G0[0] / F0[0]).real
    poles = max(abs(F0.get(i, 0)) + abs(G0.get(i, 0)) for i in (-2, -1))
    print(f"   one loop S1/(H0 s^2) = {rat1:+.12f}   (expected -1/2)")
    print(f"   two loops S1: (1-xi)-coefficient / Feynman part = {ratio:+.12f}   (claim 1/12 = {1/12:.12f});"
          f"  max |pole| = {poles:.1e};  valid S1 orderings (of 24 incl. Pa<->Pb) = {r[('2L','F','n')]}")
    print(f"   implied (1-xi) S1 in M5 units: {(-4/3)*ratio:+.10f} qq  (M5 table: -1/9 qq = {-1/9:+.10f}); "
          f"Feynman S1 / one-loop S1 ratio (normalization-free check of q-scaling): {(F0[0]/s1).real:+.8f}")
    ok &= abs(rat1 + 0.5) < 1e-9 and abs(ratio - 1 / 12) < 1e-9 and poles < 1e-8
print("ALL OK" if ok else "MISMATCH")
