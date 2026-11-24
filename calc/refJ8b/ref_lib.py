"""refJ8b (referee, independent of calc/trackJ8b): two-loop gamma5-even photon self-energy of theory B, 4D external
photons, Feynman gauge.  Own derivation and own numerics:

 * 4D traces: explicit Euclidean 4x4 gamma matrices, Wick enumeration of the Gaussian fluctuations (no FORM);
 * Gaussian (l, k) integral: own sympy derivation of det M, Q and the means mu_j per routing;
 * transverse factors: closed forms (checked by ref_fock.py against own Fock traces) and DD^2 = H derivatives by
   sympy, after the khat Gaussian (lam^m -> (n/2)_m (2 w A)^-m);
 * subdivergence: NOT Hepp sectors.  Per graph/region the divergent subgraph D = {photon} u (arc with <= 2 lines)
   is given a scale sigma = rho * tau (tau = sum of the outer parameters); plus subtraction in rho on (0,1),
   exact in n;  the overall variable is u = p^2 Q tau (Q homogeneous of degree 1);  the crossed graph is split
   into the two regions t(arc A) < t(arc B) and its complement (hard split, no overlap);
 * quadrature: tanh-sinh / exp-sinh (double exponential) tensor grids.

Units: e = 1, result in (1/16 pi^2)^2.  Returns per (graph, type): bulk (complex at n) and G0 (complex at n).
"""
import itertools
import numpy as np
import sympy as sp

# ----------------------------------------------------------------------------- gamma matrices (Euclidean, Hermitian)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
GAM = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, I2], [I2, Z2]]).astype(complex)]
for a in range(4):
    for b in range(4):
        assert np.allclose(GAM[a] @ GAM[b] + GAM[b] @ GAM[a], 2 * (a == b) * np.eye(4))
PHAT = 3                      # p along direction 4
I4 = np.eye(4, dtype=complex)

# ----------------------------------------------------------------------------- graphs
# cyclic vertex order (v1..v4); line j goes from v_j to v_{j+1}; q_j = l + sum_{i<=j} P(v_i), so q_4 = l.
SEQ = {'SE1': ('X1', 'X2', 'I', 'Ip'), 'SE2': ('X1', 'I', 'Ip', 'X2'), 'CR': ('X1', 'I', 'X2', 'Ip')}
PK = {'X1': (0, 1), 'X2': (0, -1), 'I': (1, 0), 'Ip': (-1, 0)}   # (coefficient of k, of p)


def routing(seq):
    al = []; be = []; ak = bp = 0
    for v in SEQ[seq]:
        dk, dp = PK[v]; ak += dk; bp += dp
        al.append(ak); be.append(bp)
    return al, be                       # line j (0-based) carries l + al_j k + be_j p


def arcs(seq):
    al, _ = routing(seq)
    A = [j for j in range(4) if al[j] == 1]; B = [j for j in range(4) if al[j] == 0]
    return A, B


# ----------------------------------------------------------------------------- Gaussian (sympy, own derivation)
_tt = sp.symbols('t0:4', positive=True); _s = sp.Symbol('s', positive=True)
_GAUSS = {}


def gauss_sym(seq):
    if seq in _GAUSS:
        return _GAUSS[seq]
    al, be = routing(seq)
    t = _tt; s = _s
    M = sp.Matrix([[sum(t), sum(t[j] * al[j] for j in range(4))],
                   [sum(t[j] * al[j] for j in range(4)), sum(t[j] * al[j] ** 2 for j in range(4)) + s]])
    B = sp.Matrix([sum(t[j] * be[j] for j in range(4)), sum(t[j] * al[j] * be[j] for j in range(4))])
    c = sum(t[j] * be[j] ** 2 for j in range(4))
    det = sp.expand(M.det())
    adj = M.adjugate()
    X0d = -(adj * B)                         # det * mean of (l, k) in units of p
    Qd = sp.expand(c * det - (B.T * adj * B)[0])
    mud = [sp.expand(X0d[0] + al[j] * X0d[1] + be[j] * det) for j in range(4)]
    # covariance of fluctuations of q_i, q_j (per component): (1/2)(M^-1) contracted -> Cd/det
    Cd = [[sp.expand((adj[0, 0] + (al[i] + al[j]) * adj[0, 1] + al[i] * al[j] * adj[1, 1]) / 2) for j in range(4)]
          for i in range(4)]
    out = dict(det=det, Qd=Qd, mud=mud, Cd=Cd)
    # positivity of Qd (all coefficients >= 0)
    assert all(cf > 0 for cf in sp.Poly(Qd, *t, s).coeffs()), Qd
    args = list(t) + [s]
    out['f'] = {'det': sp.lambdify(args, det, 'numpy'), 'Qd': sp.lambdify(args, Qd, 'numpy'),
                'mud': [sp.lambdify(args, m, 'numpy') for m in mud],
                'Cd': [[sp.lambdify(args, Cd[i][j], 'numpy') for j in range(4)] for i in range(4)]}
    _GAUSS[seq] = out
    return out


# ----------------------------------------------------------------------------- 4D trace tables (numerical gammas, Wick)
def partitions(items):
    """all partitions of a list into singletons ('m', i) and pairs ('p', i, j)."""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for p in partitions(rest):
        yield [('m', first)] + p
    for k in range(len(rest)):
        other = rest[:k] + rest[k + 1:]
        for p in partitions(other):
            yield [('p', first, rest[k])] + p


def trace_table(seq, typ, proj='P'):
    """List of terms (DDlines frozenset, a, b, means tuple, pairs tuple, coef).  coef includes (-i)^{#qslash},
    the 4D trace (full 4x4, the 1/2 is applied later) and the projector numerator: 'P': delta - 4 phat phat,
    'S': delta, 'L': phat phat."""
    verts = SEQ[seq]
    A, B = arcs(seq)
    terms = []
    for DDl in itertools.chain.from_iterable(itertools.combinations(range(4), r) for r in range(5)):
        DDl = frozenset(DDl)
        a = len(DDl & set(A)); b = len(DDl & set(B))
        if (a + b) % 2:
            continue
        Ql = [j for j in range(4) if j not in DDl]
        for part in partitions(Ql):
            means = tuple(sorted(x[1] for x in part if x[0] == 'm'))
            pairs = tuple(sorted((x[1], x[2]) for x in part if x[0] == 'p'))
            # slot gamma assignment for pairs
            npair = len(pairs)
            coef = 0.0
            for mu in range(4):
                for nu in range(4):
                    if proj == 'P':
                        P = (mu == nu) - 4 * (mu == PHAT) * (nu == PHAT)
                    elif proj == 'S':
                        P = (mu == nu) * 1.0
                    else:
                        P = (mu == PHAT) * (nu == PHAT) * 1.0
                    if P == 0:
                        continue
                    rhos = range(4) if typ == 'EE' else [None]
                    for rho in rhos:
                        for als in itertools.product(range(4), repeat=npair):
                            amap = {}
                            for (i, j), al_ in zip(pairs, als):
                                amap[i] = al_; amap[j] = al_
                            Mx = I4.copy()
                            for j, v in enumerate(verts):
                                if v == 'X1':
                                    Mx = Mx @ GAM[mu]
                                elif v == 'X2':
                                    Mx = Mx @ GAM[nu]
                                elif rho is not None:
                                    Mx = Mx @ GAM[rho]
                                if j in Ql:
                                    g = GAM[PHAT] if j in means else GAM[amap[j]]
                                    Mx = Mx @ (-1j * g)
                            coef += P * np.trace(Mx)
            if abs(coef) > 1e-12:
                assert abs(coef.imag) < 1e-9
                terms.append((DDl, a, b, means, pairs, coef.real))
    return terms


# ----------------------------------------------------------------------------- transverse factors after khat
oA, oB, ss, w_, n_ = sp.symbols('oA oB s w n')
_u = 1 - oA; _v = 1 - oB
_omuv = oA + oB - oA * oB; _opuv = 2 - _omuv
_R = _opuv / _omuv
_A = ss + oA * oB / _omuv / (2 * w_)
_al = 4 * w_ * _u * _v / (_omuv * _opuv)
_be = 4 * w_ * _u * _v * oA * oB / (_omuv ** 2 * _opuv)
_ga = -(2 - oA - oB) / _opuv
_K0 = _R ** n_ * (4 * sp.pi * _A) ** (-n_ / 2)
_lam1 = (n_ / 2) / (2 * w_ * _A)               # <lam> after the khat Gaussian (and W0 factored)
_BASE = {('EE', 0, 0): _K0, ('EE', 1, 1): _K0 * (n_ * _al - _lam1 * _be),
         ('cc', 0, 0): _K0 * n_ * _ga, ('cc', 1, 1): _K0 * (_lam1 * _be * (1 + (n_ - 1) * _ga) - n_ * (n_ - 1) * _al * _ga)}
_KF = {}


def Khat(typ, a, b):
    """numpy callable (oA, oB, s, w, n) for the khat-integrated transverse factor of pattern (a, b)."""
    key = (typ, a, b)
    if key in _KF:
        return _KF[key]
    f = _BASE[(typ, a % 2, b % 2)]
    for _ in range(a // 2):
        f = -2 * w_ * (1 - oA) * sp.diff(f, oA)
    for _ in range(b // 2):
        f = -2 * w_ * (1 - oB) * sp.diff(f, oB)
    _KF[key] = sp.lambdify((oA, oB, ss, w_, n_), f, 'numpy')
    return _KF[key]


# ----------------------------------------------------------------------------- density
CFG = {'brane': False}


def density(seq, typ, t, s, pp, w, n, table, deriv=True):
    """z d_z pi density (deriv) or pi density, in (t0..t3, s); arrays.  Units (16 pi^2)^-2, e = 1."""
    G = gauss_sym(seq)['f']
    args = (t[0], t[1], t[2], t[3], s)
    det = G['det'](*args)
    Q = G['Qd'](*args) / det
    mu = [G['mud'][j](*args) / det for j in range(4)]
    A, B = arcs(seq)
    tA = sum(t[j] for j in A); tB = sum(t[j] for j in B)
    ooA = -np.expm1(-2 * w * tA); ooB = -np.expm1(-2 * w * tB)
    Kc = {}
    tot = 0.0
    for (DDl, a, b, means, pairs, coef) in table:
        if (a, b) not in Kc:
            if CFG['brane']:
                if typ == 'EE' and a == 0 and b == 0:
                    Kc[(a, b)] = np.exp(-0.5 * n * np.log(4 * np.pi * s))
                else:
                    Kc[(a, b)] = 0.0
            else:
                Kc[(a, b)] = Khat(typ, a, b)(ooA, ooB, s, w, n)
        Kv = Kc[(a, b)]
        if np.isscalar(Kv) and Kv == 0.0:
            continue
        m = len(means)
        term = coef * Kv
        for j in means:
            term = term * mu[j]
        for (i, j) in pairs:
            term = term * (G['Cd'][i][j](*args) / det)
        powfac = pp ** (m / 2 - 1) / 3.0
        if deriv:
            powfac = powfac * (m / 2 - 1 - pp * Q)
        tot = tot + term * powfac
    return 0.5 / det ** 2 * np.exp(-pp * Q) * tot


def oneloop_density(T, x, pp, w, n, deriv=True):
    """One-loop z d_z pi^(1) density in (T, x) (t1 = xT, t2 = (1-x)T; dt1 dt2 = T dT dx), units 1/16pi^2, own traces.
    Line 1: q = l + p, line 2: q = l.  (ie)^2 = -1."""
    t1 = x * T; t2 = (1 - x) * T
    det = T; Qv = t1 * t2 / T
    mu1 = 1 - t1 / T; mu2 = -t1 / T            # mean of l = -(t1/T) p
    C = 0.5 / T
    # traces: projector P, (-i q1)(-i q2) pattern; DD DD pattern gives tr[g^mu g^nu] P = 0
    cmm = 0.0; cpp = 0.0
    for mu in range(4):
        for nu in range(4):
            P = (mu == nu) - 4 * (mu == PHAT) * (nu == PHAT)
            if P == 0:
                continue
            cmm += P * np.trace(GAM[mu] @ (-1j * GAM[PHAT]) @ GAM[nu] @ (-1j * GAM[PHAT]))
            for a in range(4):
                cpp += P * np.trace(GAM[mu] @ (-1j * GAM[a]) @ GAM[nu] @ (-1j * GAM[a]))
    trans = np.exp(n * np.log(1 / np.tanh(w * T)))
    # m = 2 term: cmm mu1 mu2 pp ; m = 0 term: cpp C
    f2 = cmm.real * mu1 * mu2 * pp ** 0 / 3.0; f0 = cpp.real * C / pp / 3.0
    # (z d_z)^d of (pp)^k e^{-pp Q}: d = 1 -> (k - pp Q); d = 2 -> (k - pp Q)^2 - pp Q
    for k, which in ((0, 'f2'), (-1, 'f0')):
        fac = {0: 1.0, 1: (k - pp * Qv), 2: (k - pp * Qv) ** 2 - pp * Qv}[int(deriv)]
        if which == 'f2':
            f2 = f2 * fac
        else:
            f0 = f0 * fac
    return -0.5 * T / det ** 2 * trans * np.exp(-pp * Qv) * (f2 + f0)


# ----------------------------------------------------------------------------- quadrature rules
def ts01(N, tmax=3.0):
    """tanh-sinh on (0,1): nodes x, complements 1-x (stable), weights."""
    t = np.linspace(-tmax, tmax, N); h = t[1] - t[0]
    sh = 0.5 * np.pi * np.sinh(t)
    x = 1.0 / (1.0 + np.exp(-2 * sh)); xc = 1.0 / (1.0 + np.exp(2 * sh))
    wgt = h * 0.25 * np.pi * np.cosh(t) / np.cosh(sh) ** 2
    return x, xc, wgt


def es0inf(N, tlo=-3.6, thi=2.6):
    """exp-sinh on (0, inf): x = exp((pi/2) sinh t)."""
    t = np.linspace(tlo, thi, N); h = t[1] - t[0]
    x = np.exp(0.5 * np.pi * np.sinh(t))
    wgt = h * 0.5 * np.pi * np.cosh(t) * x
    return x, wgt
