"""refF9 (referee): independent evaluator of the gamma5-odd one-fermion-loop functions at fixed internal photon
momentum, written without the worker's FORM/proper-time code.

Level picture.  With all external khat_e = 0 every operator inside an arc (between the two photon vertices) is a
function of DD, so in the DD eigenbasis an arc is an ordinary 4D Dirac line of (signed) mass mu.  The theory-B loop at
fixed K is  sum_{mu,nu} M_{mu nu} P(mu, nu),  M from Fock matrices (r1_fock.py), and P is a 4D pentagon with mass mu on
arc A (props after I1, before I2) and nu on arc B.  This module computes P.

Conventions: Euclidean hermitian gammas, g5 = g1 g2 g3 g4 (tr[g5 g1 g2 g3 g4] = 4), D(q) = i qslash + mu,
G(q) = (-i qslash + mu)/(q^2 + mu^2).  Vertex i injects P_i; propagator after vertex j (matrix order) carries
q_j = l + Q_j, Q_j = P_1 + ... + P_j.  Odd part = (1/2) tr[g5 V1 G1 V2 G2 ... V5 G5], int d^4l/(2pi)^4.
Proper time t_j = T x_j:  F = 1/(16 pi^2) * 1/2 * int_simplex d^4x [2 c0/D^3 + c1/(2 D^2) + c2/(4 D)],
<N>_{l ~ Gauss(var s^2)} = c0 + c1 s^2 + c2 s^4 (exact: N has degree <= 5 in l; 25-point degree-5 rule at two
scales), D = sum x_j (Q_j^2 + m_j^2) - (sum x_j Q_j)^2.  c0, c1, c2 are polynomials of degree <= 5 in x, obtained by
an exact least-squares fit on random points (residual reported).
EE: internal vertices gamma_alpha ... gamma_alpha (summed); cc: internal vertices = 1 (the c_a's live in M).
One loop (3 props): F = 1/(16 pi^2) 1/2 int d^2x [c0/D - c1 ln(D)/2]  (const * int c1 checked to vanish).
"""
import itertools
from math import factorial
import numpy as np
from scipy.special import roots_legendre

s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2), complex)
I2 = np.eye(2, dtype=complex)
GAM = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, I2], [I2, Z2]])]
GAM = np.array(GAM)
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
ID4 = np.eye(4, dtype=complex)
assert all(np.allclose(GAM[a] @ GAM[b] + GAM[b] @ GAM[a], 2 * (a == b) * ID4) for a in range(4) for b in range(4))
assert abs(np.trace(G5 @ GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]) - 4) < 1e-12


def slash(v):
    return np.einsum('...a,aij->...ij', v, GAM)


def eps4(a, b, c, d):
    return np.linalg.det(np.array([a, b, c, d]))


# ---------------------------------------------------------------- Gaussian degree-5 rule in 4D (unit variance)
def _gauss_rule():
    pts, wts = [np.zeros(4)], [0.25]
    for i in range(4):
        for sg in (1, -1):
            e = np.zeros(4); e[i] = 2.0 * sg
            pts.append(e); wts.append(1 / 16)
    for sg in itertools.product((1, -1), repeat=4):
        pts.append(np.sqrt(2.0) * np.array(sg)); wts.append(1 / 64)
    return np.array(pts), np.array(wts)


GP, GW = _gauss_rule()
assert abs(GW.sum() - 1) < 1e-14 and np.allclose((GW[:, None, None] * GP[:, :, None] * GP[:, None, :]).sum(0), np.eye(4))


# ---------------------------------------------------------------- monomial basis on the simplex (x1..x_{d})
def monomials(dim, deg):
    return [e for e in itertools.product(range(deg + 1), repeat=dim) if sum(e) <= deg]


def mono_eval(X, mons):
    """X: (P, dim) -> (P, nmon)"""
    out = np.ones((X.shape[0], len(mons)))
    pw = [np.ones((X.shape[0], 6)) for _ in range(X.shape[1])]
    for d in range(X.shape[1]):
        for k in range(1, 6):
            pw[d][:, k] = pw[d][:, k - 1] * X[:, d]
    for j, e in enumerate(mons):
        v = np.ones(X.shape[0])
        for d, k in enumerate(e):
            if k:
                v = v * pw[d][:, k]
        out[:, j] = v
    return out


# ---------------------------------------------------------------- numerator chains
def chain_avg(seq, P, masses, vert, X):
    """<N>(x) coefficients c0, c1, c2 at Feynman points X (Pn, nprop).  seq: list of vertex labels;
    P: dict label -> momentum; masses: per-propagator signed masses; vert: dict label -> list of (weight, 4x4)
    (a list = a sum, e.g. EE internal vertices are the 4 gamma_alpha paired by index).  Internal pair: labels 'I1','I2'
    share the summation index."""
    npr = len(seq)
    Q = np.cumsum([P[v] for v in seq], axis=0)            # (npr, 4)
    R = X @ Q                                             # (Pn, 4)
    S = Q[None, :, :] - R[:, None, :]                     # s_j
    pair = [k for k in range(len(vert.get('I1', [None])))] if 'I1' in seq else [0]
    res = []
    for scale in (0.0, 1.0, np.sqrt(2.0)):
        L = GP * scale if scale > 0 else GP[:1] * 0
        Wl = GW if scale > 0 else np.ones(1)
        tot = np.zeros(X.shape[0], complex)
        for ia in pair:
            M = np.broadcast_to(G5, (X.shape[0], len(L), 4, 4)).copy()
            for j, v in enumerate(seq):
                if v in ('I1', 'I2'):
                    Vm = vert[v][ia]
                else:
                    Vm = vert[v]
                M = M @ Vm
                Nj = -1j * slash(L[None, :, :] + S[:, None, j, :]) + masses[j] * ID4
                M = M @ Nj
            tr = np.einsum('plii->pl', M)
            tot += (tr * Wl[None, :]).sum(1)
        res.append(0.5 * tot)
    A0, A1, A2 = res
    # A(s) = c0 + c1 s^2 + c2 s^4 at s^2 = 1, 2
    c0 = A0
    c2 = (A2 - 2 * A1 + c0) / 2.0
    c1 = A1 - c0 - c2
    return c0, c1, c2, Q


# ---------------------------------------------------------------- simplex rules
def duffy_simplex(dim, g):
    """barycentric subdivision ((dim+1)! pieces), Duffy collapse at the original vertex of each piece.
    Returns points (N, dim+1) barycentric and weights summing to 1/dim!."""
    if dim == 0:
        return np.ones((1, 1)), np.ones(1)
    t, wt = roots_legendre(g)
    t = 0.5 * (t + 1); wt = 0.5 * wt
    U = np.array(list(itertools.product(t, repeat=dim)))
    WU = np.prod(np.array(list(itertools.product(wt, repeat=dim))), axis=1)
    Y = np.cumprod(U, axis=1)                    # y1 = u1, y2 = u1 u2, ...
    jac = np.prod([U[:, k] ** (dim - 1 - k) for k in range(dim)], axis=0)
    E = np.eye(dim + 1)
    pts, wts = [], []
    volsub = 1.0 / factorial(dim) / factorial(dim + 1)
    for perm in itertools.permutations(range(dim + 1)):
        V = np.array([E[list(perm[:j + 1])].mean(0) for j in range(dim + 1)])
        Xp = V[0][None, :] + sum(Y[:, k:k + 1] * (V[k + 1] - V[k])[None, :] for k in range(dim))
        pts.append(Xp)
        wts.append(WU * jac * volsub * factorial(dim))
    return np.vstack(pts), np.concatenate(wts)


def layer_rule(pA, pB, g_in, n_tau, tau_max):
    """x = (a y, (1-a) z), a = logistic(tau); resolves the a -> 0 and a -> 1 layers (soft regions at large K)."""
    yA, wA = duffy_simplex(pA - 1, g_in)
    yB, wB = duffy_simplex(pB - 1, g_in)
    tt, wt = roots_legendre(n_tau)
    tau = tau_max * tt; wtau = tau_max * wt
    a = 1 / (1 + np.exp(-tau)); b = 1 / (1 + np.exp(tau))
    pts, wts = [], []
    for ia in range(n_tau):
        jac = a[ia] ** (pA - 1) * b[ia] ** (pB - 1) * a[ia] * b[ia] * wtau[ia]
        XA = a[ia] * yA
        XB = b[ia] * yB
        PA = np.repeat(XA, len(yB), axis=0)
        PB = np.tile(XB, (len(yA), 1))
        pts.append(np.hstack([PA, PB]))
        wts.append(jac * np.outer(wA, wB).ravel())
    return np.vstack(pts), np.concatenate(wts)


_rng = np.random.default_rng(12345)


def fit_points(nprop, nfit):
    return _rng.dirichlet(np.ones(nprop), size=nfit)


def loop_value(seq, P, masses, vert, rule, nfit=500, deg=5, return_fitres=False, oneloop=False):
    """odd part of one ordering, 1/(16pi^2) included (no photon propagator)."""
    npr = len(seq)
    Xf = fit_points(npr, nfit)
    c0, c1, c2, Q = chain_avg(seq, P, masses, vert, Xf)
    mons = monomials(npr - 1, deg)
    Mf = mono_eval(Xf[:, :npr - 1], mons)
    coef, *_ = np.linalg.lstsq(Mf, np.stack([c0, c1, c2], 1), rcond=None)
    fitres = np.abs(Mf @ coef - np.stack([c0, c1, c2], 1)).max() / (np.abs(np.stack([c0, c1, c2], 1)).max() + 1e-300)
    X, W = rule
    m2 = np.asarray(masses, float) ** 2
    out = 0.0 + 0j
    for c in range(0, len(W), 200000):
        x = X[c:c + 200000]; w = W[c:c + 200000]
        R = x @ Q
        D = x @ (np.einsum('ja,ja->j', Q, Q) + m2) - np.einsum('pa,pa->p', R, R)
        cc = mono_eval(x[:, :npr - 1], mons) @ coef
        if oneloop:
            integ = cc[:, 0] / D - cc[:, 1] * np.log(D) / 2
        else:
            integ = 2 * cc[:, 0] / D ** 3 + cc[:, 1] / (2 * D ** 2) + cc[:, 2] / (4 * D)
        out += (w * integ).sum()
    out /= 16 * np.pi ** 2
    if oneloop:
        # constant * int c1 must vanish (proper-time order)
        x, w = rule
        cc = mono_eval(x[:, :npr - 1], mons) @ coef
        const = (w * cc[:, 1]).sum()
        return (out, fitres, const) if return_fitres else out
    return (out, fitres) if return_fitres else out


def sequences():
    return [('I1',) + p for p in itertools.permutations(('I2', 'e1', 'e2', 'e3'))]


def vertices(typ, eps):
    v = {f'e{i + 1}': slash(eps[i]) for i in range(3)}
    if typ == 'EE':
        v['I1'] = [GAM[a] for a in range(4)]
        v['I2'] = [GAM[a] for a in range(4)]
    else:
        v['I1'] = [ID4]
        v['I2'] = [ID4]
    return v
