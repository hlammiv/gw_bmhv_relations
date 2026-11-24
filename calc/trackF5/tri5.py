"""Odd three-photon function of theory B with three bulk legs (k_i, khat_i), all polarizations four-dimensional,
plus the transverse-vertex contraction khat_1.U on leg 1 (for the bulk Ward identity).  Generalizes
calc/trackF4/o2_triangle_onebulk.py: the transverse factors now depend on t1, t2, t3 separately and on the positions
of the two DD's (tf5_common.transverse_factors).

Gamma^{mu nu rho} = 1/(32 pi^2) int d^2x int dT e^{-T Delta} [ C0 m0 + C2 m0/(2T) + sum_pairs D0_pair m0 P_pair ],
khat_1.U^{nu rho} = 1/(32 pi^2) int d^2x int dT e^{-T Delta} sum_p B_p i (ch(3,p) + ch(1,p)),  t_i = T x_i.
For Khat = 0 the m0/(2T) term is log divergent at T -> 0 with coefficient int d^2x C2 = 0; we subtract e^{-T}/T
(proper-time order: x before T, as in trackF4).
"""
import numpy as np
from tf5_common import T4, T6, EPS, simplex_rule, transverse_factors, dlogm0_dt, gram

_cache = {}


def rule(order):
    if order not in _cache:
        _cache[order] = simplex_rule(order)
    return _cache[order]


U = np.arange(-34, 34, 0.04)
TT = np.exp(U)
DU = U[1] - U[0]


def orientation(k1, k2, k3, kh, w, order=26, want_U=False, Tchunk=None):
    """loop order (1,2,3): tr[V1 G(l-k1) V2 G(l+k3) V3 G(l)] with E(khat_1), E(khat_2), E(khat_3)."""
    XN, XW = rule(order)
    G = gram(kh)
    K2 = G.sum()
    r = np.array([-k1, k3, np.zeros(4)])
    R = XN @ r
    Delta = np.maximum(XN @ np.einsum('ia,ia->i', r, r) - np.einsum('na,na->n', R, R), 1e-300)
    t = [XN[:, i][:, None] * TT[None, :] for i in range(3)]
    m0, P12, P13, P23 = transverse_factors(G, w, *t)
    e = np.exp(-Delta[:, None] * TT[None, :])
    em = e * m0
    I0 = (em * TT).sum(1) * DU
    if K2 > 1e-24:
        I1 = em.sum(1) * DU
    else:
        I1 = (em - np.exp(-TT)[None, :]).sum(1) * DU
    J12 = (em * P12 * TT).sum(1) * DU
    J13 = (em * P13 * TT).sum(1) * DU
    J23 = (em * P23 * TT).sum(1) * DU
    s = r[None, :, :] - R[:, None, :]            # (N,3,4)
    s1, s2, s3 = s[:, 0], s[:, 1], s[:, 2]
    C0 = (-1j)**3 * np.einsum('maxbyc,na,nb,nc->nmxy', T6, s1, s2, s3)
    C2 = (-1j)**3 * (np.einsum('maxayc,nc->nmxy', T6, s3) + np.einsum('maxbya,nb->nmxy', T6, s2)
                     + np.einsum('mbxaya,nb->nmxy', T6, s1))
    D12 = (-1j) * np.einsum('mxyc,nc->nmxy', T4, s3)
    D13 = (-1j) * np.einsum('mxby,nb->nmxy', T4, s2)
    D23 = (-1j) * np.einsum('maxy,na->nmxy', T4, s1)
    Gam = np.einsum('n,nmxy->mxy', XW * I0, C0) + np.einsum('n,nmxy->mxy', XW * I1 / 2, C2) \
        + np.einsum('n,nmxy->mxy', XW * J12, D12) + np.einsum('n,nmxy->mxy', XW * J13, D13) \
        + np.einsum('n,nmxy->mxy', XW * J23, D23)
    Gam /= 32 * np.pi**2
    if not want_U:
        return Gam, None
    dl = dlogm0_dt(G, w, *t)
    pair = {(1, 2): P12, (1, 3): P13, (2, 3): P23}

    def ch(a, b):
        return -dl[a - 1] if a == b else pair[tuple(sorted((a, b)))]
    B = {3: -np.einsum('axby,na,nb->nxy', T4, s1, s2), 2: -np.einsum('axyc,na,nc->nxy', T4, s1, s3),
         1: -np.einsum('xbyc,nb,nc->nxy', T4, s2, s3)}
    V = np.zeros((4, 4), complex)
    for p in (1, 2, 3):
        Jp = (em * 1j * (ch(3, p) + ch(1, p)) * TT).sum(1) * DU
        V += np.einsum('n,nxy->xy', XW * Jp, B[p])
    return Gam, V / (32 * np.pi**2)


def full(k1, k2, k3, kh, w, order=26, want_U=False):
    """both orientations; returns Gamma (sum), and per-orientation (Gamma_a, V_a), (Gamma_b, V_b) in leg-1-2-3 index order."""
    kh = np.asarray(kh, float)
    Ga, Va = orientation(k1, k2, k3, kh, w, order, want_U)
    Gb, Vb = orientation(k1, k3, k2, kh[[0, 2, 1]], w, order, want_U)
    Gb = np.transpose(Gb, (0, 2, 1))
    if want_U:
        Vb = Vb.T
    return Ga + Gb, (Ga, Va), (Gb, Vb)


def epskk(ka, kb):
    return np.einsum('xyab,a,b->xy', EPS, ka, kb)


def coef(M, ka, kb):
    E = epskk(ka, kb)
    C = np.sum(M * E) / np.sum(E * E)
    return C, np.linalg.norm(M - C * E) / (abs(C) * np.linalg.norm(E) + 1e-300)


def leg_divs(Gm, k1, k2, k3):
    c1, r1 = coef(np.einsum('m,mxy->xy', k1, Gm), k2, k3)
    c2, r2 = coef(np.einsum('x,mxy->my', k2, Gm).T, k3, k1)
    c3, r3 = coef(np.einsum('y,mxy->mx', k3, Gm), k1, k2)
    return np.array([c1, c2, c3]), max(r1, r2, r3)


def L_pred(wv, k1, k2, k3, Csym):
    """local term for anomaly distribution 3 w_i (sum w = 1):  Csym eps^{mu nu rho sigma}[k1(w3-w2)+k2(w1-w3)+k3(w2-w1)]."""
    v = k1 * (wv[2] - wv[1]) + k2 * (wv[0] - wv[2]) + k3 * (wv[1] - wv[0])
    return Csym * np.einsum('mxys,s->mxy', EPS, v)


def w_pred(kh):
    kh = np.asarray(kh, float)
    K = kh.sum(0)
    return kh @ K / (K @ K)
