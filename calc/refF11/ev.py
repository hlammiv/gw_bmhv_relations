"""refF11 (referee of F9B): independent proper-time evaluator of the two-loop gamma5-odd one-fermion-loop function of
theory B at fixed internal photon momentum K = (k, kh), written from scratch (no worker / refF9 / F7 code imported).

Loop: gamma5 V_1 N_1 V_2 N_2 ... V_5 N_5, sequence = ('I1', perm of I2,e1,e2,e3), propagator j after vertex j,
N_j = -i (l + Q_j)slash + DD, Q_j = cumulative momenta;  G = N int dt e^{-t(q^2+H)}.
Odd part = 1/2 tr4[g5 ...] * Str[(-1)^F ...];  arc A = props between I1 and I2 (matrix order), arc B the rest.
Transverse factor depends only on the numbers (a, b) of DD's on the arcs and on t_A, t_B:
   Wg(2j,2l) = (-d_tA)^j (-d_tB)^l W00,  W00^EE = exp[-lam U V/(U+V-UV)], W00^cc = n (U-V)/(U+V-UV) W00^EE,
   U = 1-exp(-2 w tA), lam = kh^2/(2w)   (F7 closed forms; re-checked here against own Fock matrices, fock_check.py);
   odd a or b -> 0.
LL (both photon ends contracted with K): vertex = kslash E + kh.c E at I1, -kslash E^dag - kh.c E^dag at I2, with
   kh.c E = -i[DD,E] (own derivation): T00 = Wg(a,b), T10 = i[Wg(a,b+1)+Wg(a+1,b)], T01 = -i[Wg(a+1,b)-Wg(a,b+1)],
   T11 = Wg(a+2,b) - Wg(a,b+2).
4D: Gaussian l-moments done by explicit Wick contraction (<l_m l_n> = delta/(2T)); the x-dependence of each moment
coefficient is a polynomial of degree <= 5, obtained EXACTLY by Lagrange interpolation on the principal lattice of
the 4-simplex (126 nodes).
Quadrature (different from the worker's Duffy / logistic-layer rules and Gauss-in-ln T):
   arc fraction a = sum_A x: tanh-sinh on (0,1);  inside each arc: conical-product Gauss-Jacobi rule;
   T: exp-sinh, scaled by 1/(Delta + kh^2 a(1-a)).
Value returned per sequence: int d^4l/(2pi)^4 int prod dt (odd part)  (no photon propagator).
"""
import itertools
from math import factorial
import numpy as np
import sympy as sp
from scipy.special import roots_jacobi

# ------------------------------------------------------------------ gamma matrices (chiral rep, own construction)
s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
Z2 = np.zeros((2, 2), complex); I2 = np.eye(2, dtype=complex)
GAM = np.array([np.block([[Z2, -1j * si], [1j * si, Z2]]) for si in s] + [np.block([[Z2, I2], [I2, Z2]])])
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
ID4 = np.eye(4, dtype=complex)
for a_ in range(4):
    for b_ in range(4):
        assert np.allclose(GAM[a_] @ GAM[b_] + GAM[b_] @ GAM[a_], 2 * (a_ == b_) * ID4)
assert abs(np.trace(G5 @ GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]) - 4) < 1e-12


def slash(v):
    return np.einsum('...a,aij->...ij', v, GAM)


# ------------------------------------------------------------------ transverse factors (sympy -> numpy)
_U, _V, _lam, _w, _n = sp.symbols('U V lam w n', positive=True)
_den = _U + _V - _U * _V
_phi = _lam * _U * _V / _den
# W = r * exp(-phi); recursion on the prefactor r:  -d_A (r e^-phi) = e^-phi (-d_A r + r d_A phi)
_R0 = {'EE': sp.Integer(1), 'cc': _n * (_U - _V) / _den}
_dphiA = 2 * _w * (1 - _U) * sp.diff(_phi, _U)
_dphiB = 2 * _w * (1 - _V) * sp.diff(_phi, _V)


def _dA(r):   # -d/dtA on r e^{-phi};  dU/dtA = 2w(1-U)
    return -2 * _w * (1 - _U) * sp.diff(r, _U) + r * _dphiA


def _dB(r):
    return -2 * _w * (1 - _V) * sp.diff(r, _V) + r * _dphiB


_WF = {}
JMAX = 3
for typ in ('EE', 'cc'):
    rowA = [_R0[typ]]
    for j in range(JMAX):
        rowA.append(_dA(rowA[-1]))
    for j in range(JMAX + 1):
        f = rowA[j]
        for l in range(JMAX + 1):
            _WF[(typ, 2 * j, 2 * l)] = sp.lambdify((_U, _V, _lam, _w, _n), f, 'numpy', cse=True)
            if l < JMAX:
                f = _dB(f)
_EXP = sp.lambdify((_U, _V, _lam), _lam * _U * _V / _den, 'numpy')


def Wg(typ, a, b, tA, tB, kh2, w, n=1.0):
    """Wg(a,b) for type EE or cc (arrays tA, tB)"""
    if a % 2 or b % 2:
        return np.zeros(np.broadcast(tA, tB).shape)
    U = -np.expm1(-2 * w * tA); V = -np.expm1(-2 * w * tB)
    lam = kh2 / (2 * w)
    base = np.exp(-_EXP(U, V, lam)) if kh2 > 0 else 1.0
    r = np.broadcast_to(np.asarray(_WF[(typ, a, b)](U, V, lam, w, n), dtype=float), np.broadcast(tA, tB).shape)
    return r * base


def Tfac(typ, part, a, b, tA, tB, kh2, w, n=1.0):
    if typ in ('EE', 'cc'):
        return Wg(typ, a, b, tA, tB, kh2, w, n)
    W = lambda aa, bb: Wg('EE', aa, bb, tA, tB, kh2, w, n)
    if part == (0, 0):
        return W(a, b)
    if part == (1, 0):
        return 1j * (W(a, b + 1) + W(a + 1, b))
    if part == (0, 1):
        return -1j * (W(a + 1, b) - W(a, b + 1))
    if part == (1, 1):
        return W(a + 2, b) - W(a, b + 2)


# ------------------------------------------------------------------ exact numerator polynomials
def _lattice(deg=5, dim=4):
    pts = [np.array(i) / deg for i in itertools.product(range(deg + 1), repeat=dim + 1) if sum(i) == deg]
    return np.array(pts)


MONS = [e for e in itertools.product(range(6), repeat=4) if sum(e) <= 5]


def mono(X):
    """X (P, 5) barycentric -> (P, 126) monomials in x1..x4"""
    out = np.ones((X.shape[0], len(MONS)))
    for j, e in enumerate(MONS):
        for d, k in enumerate(e):
            if k:
                out[:, j] *= X[:, d] ** k
    return out


LAT = _lattice()
VINV = np.linalg.inv(mono(LAT))


def sequences():
    return [('I1',) + p for p in itertools.permutations(('I2', 'e1', 'e2', 'e3'))]


def numerator_values(seq, P, eps, typ, X, part=None):
    """At barycentric points X (P,5): dict (a, b, kmom) -> values (P,) of the Wick-contracted l-moment coefficient
    of 1/2 tr[g5 ...] with a, b DD's on arcs A, B.  kmom = number of <ll> contractions (factor s^(2 kmom))."""
    Q = np.cumsum([P[v] for v in seq], axis=0)
    R = X @ Q
    Sv = Q[None, :, :] - R[:, None, :]            # (P, 5, 4)
    Sl = -1j * slash(Sv)                          # (P, 5, 4, 4)
    pos2 = seq.index('I2')
    arcA = set(range(pos2))
    npt = X.shape[0]
    # vertex 4D matrices; internal pair index list
    def vmat(v, al):
        if v.startswith('e'):
            return slash(eps[int(v[1]) - 1])
        if typ == 'EE':
            return GAM[al]
        if typ == 'cc':
            return ID4
        # LL
        i = part[0] if v == 'I1' else part[1]
        if i == 1:
            return ID4
        kk = P['I1']
        return slash(kk) if v == 'I1' else -slash(kk)
    alphas = range(4) if typ == 'EE' else [0]
    out = {}
    for opts in itertools.product('SDL', repeat=5):
        Lpos = [j for j in range(5) if opts[j] == 'L']
        if len(Lpos) % 2:
            continue
        Dpos = [j for j in range(5) if opts[j] == 'D']
        a = sum(1 for j in Dpos if j in arcA); b = len(Dpos) - a
        if typ in ('EE', 'cc') and (a % 2 or b % 2):
            continue
        if typ == 'LL':
            # only (a,b) with some nonzero T: need parities giving even arguments
            pi, pj = part
            ok = {(0, 0): (a % 2 == 0 and b % 2 == 0), (1, 0): (a + b) % 2 == 1, (0, 1): (a + b) % 2 == 1,
                  (1, 1): (a % 2 == 0 and b % 2 == 0)}[part]
            if not ok:
                continue
        if len(Lpos) == 0:
            pairings = [[]]
        elif len(Lpos) == 2:
            pairings = [[(Lpos[0], Lpos[1])]]
        else:
            l0, l1, l2, l3 = Lpos
            pairings = [[(l0, l1), (l2, l3)], [(l0, l2), (l1, l3)], [(l0, l3), (l1, l2)]]
        tot = np.zeros(npt, complex)
        for pr in pairings:
            for idx in itertools.product(range(4), repeat=len(pr)):
                mu = {}
                for (i1, i2), m in zip(pr, idx):
                    mu[i1] = m; mu[i2] = m
                for al in alphas:
                    M = np.broadcast_to(G5, (npt, 4, 4))
                    for j, v in enumerate(seq):
                        M = M @ vmat(v, al)
                        o = opts[j]
                        if o == 'S':
                            M = M @ Sl[:, j]
                        elif o == 'L':
                            M = M @ (-1j * GAM[mu[j]])
                    tot += 0.5 * np.einsum('pii->p', M)
        key = (a, b, len(Lpos) // 2)
        out[key] = out.get(key, 0) + tot
    return out


def numerator_poly(seq, P, eps, typ, part=None, check=True):
    vals = numerator_values(seq, P, eps, typ, LAT, part)
    coef = {k: VINV @ v for k, v in vals.items()}
    if check:
        Xr = np.random.default_rng(7).dirichlet(np.ones(5), size=5)
        vr = numerator_values(seq, P, eps, typ, Xr, part)
        Mr = mono(Xr)
        err = max(np.abs(Mr @ coef[k] - vr[k]).max() / (np.abs(vr[k]).max() + 1e-300) for k in vr)
        assert err < 1e-9, err
    return coef


# ------------------------------------------------------------------ quadrature
def tanh_sinh01(h, tmax):
    t = np.arange(-tmax, tmax + h / 2, h)
    s_ = 0.5 * np.pi * np.sinh(t)
    a = 1 / (1 + np.exp(-2 * s_)); b = 1 / (1 + np.exp(2 * s_))
    w = h * 0.5 * np.pi * np.cosh(t) * 2 * a * b
    return a, b, w


def conical(m, g):
    """rule on the m-simplex {y_i>=0, sum<=1} in barycentric form (N, m+1), weights summing to 1/m!"""
    if m == 0:
        return np.ones((1, 1)), np.ones(1)
    nodes = []
    for k in range(m):
        al = m - 1 - k
        x, wx = roots_jacobi(g, al, 0)
        sk = (1 + x) / 2; wk = wx / 2 ** (al + 1)
        nodes.append((sk, wk))
    pts, wts = [], []
    for combo in itertools.product(*[range(g)] * m):
        rem = 1.0; y = []; wt = 1.0
        for k, i in enumerate(combo):
            sk, wk = nodes[k][0][i], nodes[k][1][i]
            y.append(rem * sk); rem *= (1 - sk); wt *= wk
        pts.append(y + [rem]); wts.append(wt)
    return np.array(pts), np.array(wts)


for m_ in (1, 2, 3):
    _p, _w_ = conical(m_, 5)
    assert abs(_w_.sum() - 1 / factorial(m_)) < 1e-13
    assert abs((_w_ * _p[:, 0] ** 3 * _p[:, -1] ** 2).sum() -
               factorial(3) * factorial(2) / factorial(m_ + 5)) < 1e-13


def sector(m, g, nodes=None):
    """primary sector decomposition of the m-simplex (sector i: y_i largest, t_k = y_k/y_i in [0,1]^m, measure
    (1+sum t)^-(m+1)), then each cube split by its largest t (t_l = r, t_k = r u_k, Jacobian r^(m-1)), Gauss-Legendre
    in r and u.  Regularizes the homogeneous-degree-0 corner behaviour of massless lines.  Weights sum to 1/m!."""
    if m == 0:
        return np.ones((1, 1)), np.ones(1)
    if nodes is None:
        xg, wg = np.polynomial.legendre.leggauss(g)
        xg = (xg + 1) / 2; wg = wg / 2
    else:
        xg, _, wg = nodes
        g = len(xg)
    pts, wts = [], []
    for i in range(m + 1):
        others = [k for k in range(m + 1) if k != i]
        for l in range(m):
            for combo in itertools.product(range(g), repeat=m):
                r = xg[combo[0]]; wt = wg[combo[0]] * r ** (m - 1)
                t = np.empty(m); t[l] = r
                us = [k for k in range(m) if k != l]
                for q, k in enumerate(us):
                    t[k] = r * xg[combo[q + 1]]; wt *= wg[combo[q + 1]]
                y = np.empty(m + 1); y[i] = 1.0
                for q, k in enumerate(others):
                    y[k] = t[q]
                S_ = y.sum()
                pts.append(y / S_); wts.append(wt * S_ ** (-(m + 1)))
    return np.array(pts), np.array(wts)


for m_ in (1, 2, 3):
    _p, _w_ = sector(m_, 12)
    assert abs(_w_.sum() - 1 / factorial(m_)) < 1e-10, (m_, _w_.sum())
    assert abs((_w_ * _p[:, 0] ** 2 * _p[:, -1]).sum() - factorial(2) / factorial(m_ + 3)) < 1e-6


INNER = {'conical': conical, 'sector': sector}
INNER_RULE = 'sector'


def merged4(g, gv=4):
    """rule on the 3-simplex (4 props) whose first and last props carry the same momentum (self-energy class): the
    exponent depends on y1 + y4 = s only, so y1 = s v, y4 = s (1 - v) (Jacobian s), v by Gauss-Legendre (the
    numerator is a polynomial in v), (s, y2, y3) by the inner rule on the 2-simplex."""
    z, wz = INNER[INNER_RULE](2, g)
    xv, wv = np.polynomial.legendre.leggauss(gv); xv = (xv + 1) / 2; wv = wv / 2
    pts, wts = [], []
    for iv in range(gv):
        sv = z[:, 0]
        pts.append(np.stack([sv * xv[iv], z[:, 1], z[:, 2], sv * (1 - xv[iv])], 1))
        wts.append(wz * sv * wv[iv])
    return np.vstack(pts), np.concatenate(wts)


MERGE_SE = True
SE_RULE = 'sector'
SE_H = None; SE_T = None   # tanh-sinh step / range of the merged sector rule (None: those of the a rule)


def se_sector(h, tmax, g, hard_first, gv=4):
    """self-energy class: primary sector decomposition of the merged 3-simplex (x_h, s, x2, x3), s = x1 + x4, which
    regularizes all four loci where Delta = 0 (they are its corners); x1 = s v, x4 = s (1 - v), v Gauss-Legendre."""
    Y, Wy = sector(3, 0, nodes=tanh_sinh01(SE_H or h, SE_T or tmax))
    xv, wv = np.polynomial.legendre.leggauss(gv); xv = (xv + 1) / 2; wv = wv / 2
    Xs, Ws = [], []
    for iv in range(gv):
        xh, sm, x2, x3 = Y.T
        x1 = sm * xv[iv]; x4 = sm * (1 - xv[iv])
        Xs.append(np.stack([xh, x1, x2, x3, x4], 1) if hard_first else np.stack([x1, x2, x3, x4, xh], 1))
        Ws.append(Wy * sm * wv[iv])
    X = np.vstack(Xs); W = np.concatenate(Ws)
    xh = X[:, 0] if hard_first else X[:, 4]
    return X, W, xh


def se_rule(h, tmax, g, hard_first, gv=4):
    """self-energy class: hard prop x_h, soft arc (x1, x2, x3, x4) with x1, x4 the same momentum.
    rho = 1 - (x1 + x4): tanh-sinh;  (x_h, x2, x3) = rho (beta, (1-beta) gam, (1-beta)(1-gam)): beta tanh-sinh,
    gam Gauss-Legendre;  x1 = (1-rho) v, x4 = (1-rho)(1-v): v Gauss-Legendre (numerator polynomial in v).
    Measure rho^2 (1-rho) (1-beta).  Returns barycentric points in propagator order and the hard fraction a."""
    r, rb, wr = tanh_sinh01(h, tmax)
    be, beb, wb = tanh_sinh01(h, tmax)
    xg, wg = np.polynomial.legendre.leggauss(g); xg = (xg + 1) / 2; wg = wg / 2
    xv, wv = np.polynomial.legendre.leggauss(gv); xv = (xv + 1) / 2; wv = wv / 2
    R, B, G, V = np.meshgrid(np.arange(len(r)), np.arange(len(be)), np.arange(g), np.arange(gv), indexing='ij')
    R = R.ravel(); B = B.ravel(); G = G.ravel(); V = V.ravel()
    rho, srho = r[R], rb[R]; bet, sbet = be[B], beb[B]; gam = xg[G]; v = xv[V]
    xh = rho * bet; x2 = rho * sbet * gam; x3 = rho * sbet * (1 - gam); x1 = srho * v; x4 = srho * (1 - v)
    W = wr[R] * wb[B] * wg[G] * wv[V] * rho ** 2 * srho * sbet
    if hard_first:      # sequence I1 I2 e e e : props (hard, x1, x2, x3, x4)
        X = np.stack([xh, x1, x2, x3, x4], 1)
    else:               # sequence I1 e e e I2 : props (x1, x2, x3, x4, hard)
        X = np.stack([x1, x2, x3, x4, xh], 1)
    return X, W, xh


def build_rule(pA, h_a, tmax_a, g):
    a, b, wa = tanh_sinh01(h_a, tmax_a)
    yA, wyA = INNER[INNER_RULE](pA - 1, g)
    yB, wyB = INNER[INNER_RULE](4 - pA, g)
    if MERGE_SE and pA == 1:
        yB, wyB = merged4(g)
    if MERGE_SE and pA == 4:
        yA, wyA = merged4(g)
    P, W, AF = [], [], []
    for ia in range(len(a)):
        jac = a[ia] ** (pA - 1) * b[ia] ** (4 - pA) * wa[ia]
        XA = np.repeat(a[ia] * yA, len(yB), axis=0)
        XB = np.tile(b[ia] * yB, (len(yA), 1))
        P.append(np.hstack([XA, XB])); W.append(jac * np.outer(wyA, wyB).ravel())
        AF.append(np.full(len(yA) * len(yB), a[ia]))
    return np.vstack(P), np.concatenate(W), np.concatenate(AF)


def exp_sinh(h, tl, tr):
    t = np.arange(-tl, tr + h / 2, h)
    T = np.exp(0.5 * np.pi * np.sinh(t))
    w = h * 0.5 * np.pi * np.cosh(t) * T
    return T, w


# ------------------------------------------------------------------ one sequence
def F_seq(seq, P, eps, typ, kh2, w, rule_par, part=None, n=1.0, chunk=4000):
    h_a, tmax_a, g, h_T, tl, tr = rule_par
    coef = numerator_poly(seq, P, eps, typ, part)
    pA = seq.index('I2')
    if MERGE_SE and pA in (1, 4):
        X, WX, xh = (se_rule if SE_RULE == 'rho' else se_sector)(h_a, tmax_a, g, pA == 1)
        AF = xh if pA == 1 else 1 - xh
    else:
        X, WX, AF = build_rule(pA, h_a, tmax_a, g)
    if not hasattr(F_seq, 'npts'):
        F_seq.npts = {}
    F_seq.npts[pA] = len(WX)
    Q = np.cumsum([P[v] for v in seq], axis=0)
    Tn, wT = exp_sinh(h_T, tl, tr)
    tot = 0j
    for c0 in range(0, len(WX), chunk):
        x = X[c0:c0 + chunk]; wx = WX[c0:c0 + chunk]; af = AF[c0:c0 + chunk]
        Dl = np.zeros(len(x))          # stable form: sum_{i<j} x_i x_j (Q_i - Q_j)^2
        for i in range(5):
            for j in range(i + 1, 5):
                Dl += x[:, i] * x[:, j] * ((Q[i] - Q[j]) @ (Q[i] - Q[j]))
        sc = 1.0 / np.maximum(Dl + kh2 * af * (1 - af), 1e-40)
        T = sc[:, None] * Tn[None, :]                  # (p, nT)
        wt = sc[:, None] * wT[None, :]
        tA = T * af[:, None]; tB = T * (1 - af[:, None])
        E = np.exp(-T * Dl[:, None])
        Mx = mono(x)
        acc = np.zeros(len(wx), complex)
        cacheW = {}
        for (a, b, km), cf in coef.items():
            if (a, b) not in cacheW:
                cacheW[(a, b)] = Tfac(typ, part, a, b, tA, tB, kh2, w, n)
            Wt = cacheW[(a, b)]
            if np.isscalar(Wt) or not np.any(Wt):
                continue
            pol = Mx @ cf
            integ = (T ** (2 - km)) * (2.0 ** (-km)) * E * Wt
            acc += pol * (integ * wt).sum(1)
        tot += (wx * acc).sum()
    return tot / (16 * np.pi ** 2)


def classify(seq):
    return 'SE' if seq.index('I2') in (1, 4) else 'V'


P1 = np.array([0.3, -0.5, 0.2, 0.4]); P2 = np.array([-0.6, 0.1, 0.35, -0.2])
PEXT = np.array([P1, P2, -P1 - P2])
EPS = np.random.default_rng(1).normal(size=(3, 4))


def Gamma(k, kh2, w, typ, rule_par, part=None, n=1.0, split=False):
    P = {'I1': k, 'I2': -k, 'e1': PEXT[0], 'e2': PEXT[1], 'e3': PEXT[2]}
    vals = {s_: F_seq(s_, P, EPS, typ, kh2, w, rule_par, part, n) for s_ in sequences()}
    return vals
