"""refF6 / r2: independent recomputation of the gamma5-odd triangle of theory B with one bulk leg (referee code).

Differences from calc/trackF4/o2: own (chiral-basis) gamma matrices; loop momentum averaged by exact second differences
(cubic numerators) instead of hand-written contraction tensors; own momentum routing (q3 = l, q2 = l + k3, q1 = l - k1 is
the same physical loop but the s_i are built independently); simplex by squared-coordinate quadrilateral maps; proper-time
integrals by adaptive scipy.quad_vec; S == 1 case with an explicit proper-time cutoff eps (E1 function) so that the
coefficient of ln(eps) is tested rather than dropped.

Odd part:  Gamma^{mu nu rho} = (1/2) int d^4l/(2pi)^4 sum_orient tr[g5 g^mu G(q1) g^nu G(q2) g^rho G(q3)] x Str-weights,
G(q) = (-i qslash + DD)/(q^2 + H).  m = 0 numerator weight S(T), m = 2 weight -S'(T); transverse vertex c_a E with one DD
gives R_a = -2i khat_a S'/khat^2.
"""
import numpy as np
np.seterr(over='ignore')
from scipy.integrate import quad_vec, quad
from scipy.special import exp1, roots_legendre

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)

# ---------------------------------------------------------------- gammas (chiral basis, hermitian)
s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
Z2, I2 = np.zeros((2, 2)), np.eye(2)
gam = np.array([np.block([[Z2, -1j * sk], [1j * sk, Z2]]) for sk in s] + [np.block([[Z2, I2], [I2, Z2]])])
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]
for a in range(4):
    for b in range(4):
        assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * np.eye(4))
    assert np.allclose(gam[a], gam[a].conj().T)
assert np.isclose(np.trace(g5 @ gam[0] @ gam[1] @ gam[2] @ gam[3]), 4)
import itertools
EPS = np.zeros((4,) * 4)
for p in itertools.permutations(range(4)):
    EPS[p] = np.linalg.det(np.eye(4)[list(p)])

def sl(v):            # v (...,4) -> (...,4,4)
    return np.einsum('...a,aij->...ij', v, gam)

I4 = np.eye(4)
def tr3(A, B, C):
    """tr[g5 g^m A g^n B g^o C] for batches A,B,C (P,4,4) -> (P,4,4,4)."""
    return np.einsum('ij,mjk,pkl,nlq,pqr,ors,psi->pmno', g5, gam, A, gam, B, gam, C, optimize=True)

def tr2U(A, B, C):
    """transverse vertex at leg 1 (no gamma there): tr[g5 A g^n B g^o C] -> (P,4,4)."""
    return np.einsum('ij,pjk,nkl,plq,oqr,pri->pno', g5, A, gam, B, gam, C, optimize=True)

# ---------------------------------------------------------------- simplex rule: three quadrilaterals around vertices
def simplex_nodes(order):
    g, wg = roots_legendre(order)
    g = 0.5 * (g + 1); wg = 0.5 * wg
    # squared coordinates cluster at the vertex corner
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

# ---------------------------------------------------------------- transverse weights
def S(T, lam, w):
    return np.exp(-0.5 * lam / np.tanh(w * T))
def mSp(T, lam, w):   # -S'
    return -S(T, lam, w) * 0.5 * lam * w / np.sinh(w * T)**2

def Tints(Delta, lam, w):
    if lam is None:
        return None
    def f(v):
        T = np.exp(v)
        e = np.exp(-T * Delta)
        return np.concatenate([T * S(T, lam, w) * e, S(T, lam, w) * e, T * mSp(T, lam, w) * e])
    r, err = quad_vec(f, -40.0, 30.0, epsabs=1e-13, epsrel=1e-11, limit=4000)
    P = Delta.size
    return r[:P], r[P:2 * P], r[2 * P:]

# ---------------------------------------------------------------- one orientation
def orient(k1, k2, k3, lam, w, X, W, eps=None):
    """legs: 1=(mu,k1,khat) ; 2=(nu,k2,0) ; 3=(rho,k3,0); loop tr[V1 G(q1) V2 G(q2) V3 G(q3)],
    q3 = l, q2 = l + k3, q1 = l + k3 + k2.   Returns Gamma[mu,nu,rho], khat.U[nu,rho]."""
    p = np.array([k3 + k2, k3, np.zeros(4)])
    Pm = X @ p
    Delta = X @ np.einsum('ia,ia->i', p, p) - np.einsum('na,na->n', Pm, Pm)
    Delta = np.maximum(Delta, 1e-300)
    sv = p[None, :, :] - Pm[:, None, :]           # (P,3,4)
    m = -1j
    S1, S2, S3 = (m * sl(sv[:, i]) for i in range(3))
    N0 = tr3(S1, S2, S3)
    # Laplacian in u by exact second differences (numerator is cubic in u)
    lap = np.zeros_like(N0)
    for a in range(4):
        e = np.zeros(4); e[a] = 1.0
        for sg in (+1, -1):
            lap += tr3(*(m * sl(sv[:, i] + sg * e) for i in range(3)))
        lap -= 2 * N0
    one = np.broadcast_to(I4, S1.shape)
    N2 = tr3(S1, one, one) + tr3(one, S2, one) + tr3(one, one, S3)      # two DD's, one qslash
    # transverse vertex at leg 1, exactly one DD
    NU = tr2U(one, S2, S3) + tr2U(S1, one, S3) + tr2U(S1, S2, one)
    lapU = np.zeros_like(NU)
    for a in range(4):
        e = np.zeros(4); e[a] = 1.0
        for sg in (+1, -1):
            T1, T2, T3 = (m * sl(sv[:, i] + sg * e) for i in range(3))
            lapU += tr2U(one, T2, T3) + tr2U(T1, one, T3) + tr2U(T1, T2, one)
        lapU -= 2 * NU
    if lam is None:      # S == 1, proper-time cutoff eps on T
        I0 = 1 / Delta
        I1 = exp1(eps * Delta)
        J = np.zeros_like(Delta)
        KR0 = np.zeros_like(Delta); KR1 = np.zeros_like(Delta)
    else:
        I0, I1, J = Tints(Delta, lam, w)
        KR0 = 2j * J        # int dT khat.R e^{-T Delta}, khat.R = -2i S'
        KR1 = None
    Wt = W[:, None, None, None]
    G = np.sum(Wt * (N0 * I0[:, None, None, None] + 0.25 * lap * I1[:, None, None, None] + N2 * J[:, None, None, None]), 0)
    KU = np.sum(W[:, None, None] * NU * KR0[:, None, None], 0)
    lapU_norm = np.abs(lapU).max()
    return G / (32 * np.pi**2), KU / (32 * np.pi**2), lapU_norm, np.sum(Wt * lap, 0) * 0.25 / (32 * np.pi**2)

def full(k1, k2, k3, lam, w, X, W, eps=None):
    Ga, Ua, la, ca = orient(k1, k2, k3, lam, w, X, W, eps)
    Gb, Ub, lb, cb = orient(k1, k3, k2, lam, w, X, W, eps)
    G = Ga + np.transpose(Gb, (0, 2, 1))
    U = Ua + Ub.T
    return G, U, (Ga, Ua, Gb, Ub), max(la, lb), ca + np.transpose(cb, (0, 2, 1))

def epskk(a, b):
    return np.einsum('xyab,a,b->xy', EPS, a, b)

def fitc(M, a, b):
    E = epskk(a, b)
    c = np.sum(M * E) / np.sum(E * E)
    return c, np.linalg.norm(M - c * E) / (abs(c) * np.linalg.norm(E))

def legdiv(G, k1, k2, k3):
    c1, r1 = fitc(np.einsum('m,mxy->xy', k1, G), k2, k3)
    c2, r2 = fitc(np.einsum('x,mxy->ym', k2, G), k3, k1)
    c3, r3 = fitc(np.einsum('y,mxy->mx', k3, G), k1, k2)
    return np.array([c1, c2, c3]), max(r1, r2, r3)

def Fclosed(k1, k2, k3, lam, w, X, W):
    p = np.array([k3 + k2, k3, np.zeros(4)])
    Pm = X @ p
    Delta = np.maximum(X @ np.einsum('ia,ia->i', p, p) - np.einsum('na,na->n', Pm, Pm), 1e-300)
    I0, _, _ = Tints(Delta, lam, w)
    return 2 * np.sum(W * Delta * I0)

# ================================================================ runs
import sys
order = int(sys.argv[1]) if len(sys.argv) > 1 else 24
X, W = simplex_nodes(order)
print(f'simplex order {order}: {len(W)} nodes, sum w = {W.sum():.15f}')

kA2 = np.array([0.3, -0.5, 0.2, 0.7]); kA3 = np.array([-0.4, 0.1, 0.6, -0.2])     # worker's set
kB2 = np.array([0.55, 0.2, -0.35, 0.1]); kB3 = np.array([0.05, -0.6, 0.25, 0.45])  # referee's set

# ---- S == 1 (all khat = 0) with explicit cutoff
for lab, k2, k3 in (('A', kA2, kA3), ('B', kB2, kB3)):
    k1 = -k2 - k3
    res = {}
    for eps in (1e-9, 1e-13):
        G, U, parts, _, lncoef = full(k1, k2, k3, None, 1.0, X, W, eps)
        res[eps] = G
    dG = np.abs(res[1e-9] - res[1e-13]).max() / np.abs(res[1e-13]).max()
    print(f'      max |coefficient of -ln eps| = {np.abs(lncoef).max():.1e}  (vs |Gamma| {np.abs(res[1e-13]).max():.1e})')
    check(f'[{lab}] S==1: no ln(eps) dependence (coefficient of the would-be log integrates to 0)', dG < 1e-10, f'rel {dG:.1e} (eps 1e-9 vs 1e-13)')
    G = res[1e-13]
    C, r = legdiv(G, k1, k2, k3)
    print(f'[{lab}] S==1 leg divergences C = {C}, residual {r:.1e};  |C| 12 pi^2 = {np.abs(C) * 12 * np.pi**2}')
    check(f'[{lab}] S==1 Bose symmetric and |C| = 1/12pi^2', np.allclose(C, C[0], rtol=1e-7) and abs(abs(C[0]) * 12 * np.pi**2 - 1) < 1e-6)
    # Bose symmetry of the tensor itself under (mu,k1) <-> (nu,k2): recompute with legs relabelled is a different
    # set of momenta; instead test full permutation symmetry via the orientation-sum structure
    if lab == 'A':
        Gsym_A, Csym = G, C[0]
    # per-orientation divergences (each orientation alone is not Bose symmetric)
    Ga = parts[0]
    Ca, _ = legdiv(Ga, k1, k2, k3)
    print(f'      orientation (1,2,3) alone: leg divergences / C = {np.round(Ca / C[0], 6)}')

# ---- one bulk leg
print('\none bulk leg:')
table = {}
for lab, k2, k3, scale, w, lam in (('A', kA2, kA3, 1.0, 1.0, 0.5), ('A', kA2, kA3, 1.0, 1.0, 2.0), ('A', kA2, kA3, 0.1, 1.0, 1.0),
                                    ('A', kA2, kA3, 1.0, 1.0, 1e-4), ('B', kB2, kB3, 1.0, 0.7, 0.3), ('B', kB2, kB3, 0.05, 0.7, 0.3),
                                    ('B', kB2, kB3, 1.0, 0.7, 1e-4)):
    k2s, k3s = scale * k2, scale * k3
    k1 = -k2s - k3s
    G, U, parts, lapU, _ = full(k1, k2s, k3s, lam, w, X, W)
    Ga, Ua, Gb, Ub = parts
    nrm = np.abs(np.einsum('m,mxy->xy', k1, G)).max()
    wiA = np.abs(np.einsum('m,mxy->xy', k1, Ga) + Ua).max() / nrm
    wiB = np.abs(np.einsum('m,mxy->xy', k1, Gb) + Ub).max() / nrm
    w2 = np.abs(np.einsum('x,mxy->my', k2s, G)).max() / nrm
    w3 = np.abs(np.einsum('y,mxy->mx', k3s, G)).max() / nrm
    c1, r1 = fitc(np.einsum('m,mxy->xy', k1, G), k2s, k3s)
    Ccov = 3 * Csym
    F = c1 / Ccov
    Fc = Fclosed(k1, k2s, k3s, lam, w, X, W)
    print(f'[{lab}] scale {scale} w {w} lam {lam}: bulk WI per orientation {wiA:.1e} {wiB:.1e}; 4D WI legs 2,3 {w2:.1e} {w3:.1e};'
          f' lapU {lapU:.1e}; F = {F.real:.8f}{F.imag:+.1e}i (fit resid {r1:.1e}), closed 2 int Delta I0 = {Fc:.8f},'
          f' e^(-lam/2) = {np.exp(-lam/2):.8f}')
    check(f'[{lab}] s{scale} lam{lam}: bulk WI, 4D WI', max(wiA, wiB) < 1e-8 and max(w2, w3) < 1e-8)
    check(f'[{lab}] s{scale} lam{lam}: F = closed form', abs(F - Fc) < 1e-7 and r1 < 1e-7)
    table[(lab, scale, w, lam)] = (F.real, G, U, k1, k2s, k3s)

# worker's table values (scale 1: lam 0.5 -> 0.718619, lam 2 -> 0.312586; scale 0.1 lam 1 -> 0.605790)
for key, val in ((('A', 1.0, 1.0, 0.5), 0.718619), (('A', 1.0, 1.0, 2.0), 0.312586), (('A', 0.1, 1.0, 1.0), 0.605790)):
    check(f'worker table F{key} = {val}', abs(table[key][0] - val) < 2e-6, f'referee {table[key][0]:.7f}')
# small 4D momenta: F -> exp(-lam/2)
Fsm = table[('B', 0.05, 0.7, 0.3)][0]
check('F -> exp(-khat^2/4w) at small 4D momenta (set B, scale 0.05)', abs(Fsm / np.exp(-0.15) - 1) < 2e-3, f'ratio {Fsm/np.exp(-0.15):.6f}')

# ---- non-uniform limit: local term L
for lab, key in (('A', ('A', 1.0, 1.0, 1e-4)), ('B', ('B', 1.0, 0.7, 1e-4))):
    F, G, U, k1, k2, k3 = table[key]
    Gs, _, _, _, _ = full(k1, k2, k3, None, 1.0, X, W, 1e-13)
    Cs, _ = legdiv(Gs, k1, k2, k3)
    L = G - Gs
    # fit L = eps^{mu nu rho sigma}(a k2 + b k3)_sigma
    B2 = np.einsum('mxys,s->mxy', EPS, k2); B3 = np.einsum('mxys,s->mxy', EPS, k3)
    Mtx = np.array([[np.sum(B2 * B2), np.sum(B2 * B3)], [np.sum(B3 * B2), np.sum(B3 * B3)]])
    ab = np.linalg.solve(Mtx, [np.sum(L * B2), np.sum(L * B3)])
    resid = np.linalg.norm(L - ab[0] * B2 - ab[1] * B3) / np.linalg.norm(L)
    print(f'[{lab}] L = eps(a k2 + b k3): a/C_sym = {ab[0]/Cs[0]:.5f}, b/C_sym = {ab[1]/Cs[0]:.5f}, resid {resid:.1e};'
          f'  a 12pi^2 = {ab[0]*12*np.pi**2:.5f}')
    dL, _ = legdiv(L, k1, k2, k3)
    dG, _ = legdiv(G, k1, k2, k3)
    print(f'      leg divergences of L / C_sym = {np.round((dL / Cs[0]).real, 4)};  of lim Gamma / C_sym = {np.round((dG / Cs[0]).real, 4)}')
    check(f'[{lab}] L = (i/12pi^2) eps (k2 - k3) up to O(sqrt lam)', abs(ab[0] / Cs[0] - 1) < 5e-3 and abs(ab[1] / Cs[0] + 1) < 5e-3 and resid < 5e-3)

# ---- transverse current U^a = -(khat^a/khat^2) k1.Gamma  (n = 1: trivially parallel)
F, G, U, k1, k2, k3 = table[('B', 1.0, 0.7, 0.3)]
check('khat.U = -k1.Gamma (sum of orientations)', np.abs(U + np.einsum('m,mxy->xy', k1, G)).max() < 1e-9 * np.abs(U).max())

# ---- sign / phase of C
print(f'\nphase: C_sym = {Csym:.10f}  (i/12pi^2 = {1/(12*np.pi**2):.10f} i)')
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
