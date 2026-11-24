"""Track J8b: Hepp-sector integration of the two-loop density of j8_core, with the subdivergence handled by a plus
subtraction, exact in n.

Parameters P = (t1, t2, t3, t4, s) (indices 0..4; t_j follows vertex j of the sequence, s = photon).  Hepp sector
sigma (a permutation): P[sigma_0] = T, P[sigma_k] = P[sigma_{k-1}] y_k, y_k in (0,1); Jacobian T^4 y1^3 y2^2 y3.
The divergent sets (after the projector and z d_z): D = {photon} u arc, for arcs with <= 2 lines (self-energy and
vertex subgraphs).  In a sector whose smallest |D| parameters are D, direction kd = 5 - |D| is divergent:
    I = y^{-1-n/2} g(y),  int_0^1 I dy = int_0^1 y^{-1-n/2} [g(y) - g(0)] dy - (2/n) g(0),
exact for every n (continuation from Re n < 0).  At n -> 0:  -(2/n) g(0;0) - 2 d_n g(0;0) + int (g(y;0)-g(0;0))/y.
The n-derivatives are taken by complex step (n = n0 + i h).  g(0) by quadratic extrapolation from y = e, 2e, 4e.
Non-divergent directions: Gauss-Legendre in r, y = r^2.  T: Gauss-Legendre in ln T between point-dependent bounds.
Returns per sector: 'bulk' (complex, at n), 'g0' (complex, int of g(0;n) over the other variables).
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools
import numpy as np
from scipy.special import roots_legendre

import j8_core as C
import j8_traces as TR

PERMS = list(itertools.permutations(range(5)))


def div_sets(seq):
    al, be, arc = TR.coeffs(TR.SEQS[seq])
    A = {j for j in range(4) if arc[j] == 'A'}; B = {j for j in range(4) if arc[j] == 'B'}
    return [frozenset(X | {4}) for X in (A, B) if len(X) <= 2]


def div_dir(seq, perm):
    for D in div_sets(seq):
        m = len(D)
        if frozenset(perm[5 - m:]) == D:
            return 5 - m
    return None


def params(perm, T, Y):
    """T: (N,), Y: (4, N) -> P (5, N)."""
    P = np.empty((5,) + T.shape)
    cur = T.copy()
    P[perm[0]] = cur
    for k in range(4):
        cur = cur * Y[k]
        P[perm[k + 1]] = cur
    return P


MODE = {'proj': 'P', 'which': 1, 'tlo': 1e-7}   # which = 1: z d_z pi density; 0: pi density; tlo: lower T cut


def density(seq, typ, P, pp, w, n):
    return C.twoloop(seq, typ, P[:4], P[4], pp, w, n, deriv=True, proj=MODE['proj'])[MODE['which']]


def t_bounds(seq, perm, Y, pp, w):
    P1 = params(perm, np.ones(Y.shape[1]), Y)
    det, Q, *_ = C.gaussian(seq, P1[:4], P1[4])
    Qu = np.maximum(Q, 1e-300)
    hi = np.log(60.0 / (pp * Qu))
    lo = np.log(MODE['tlo'] * np.minimum(1.0 / w, 1.0 / (pp * Qu)))
    hi = np.maximum(hi, np.log(60.0 / w))
    return lo, hi


def _tint(seq, typ, perm, Yc, pp, w, n, xT, wT):
    """int dT T^4 density at fixed Y (4, N), T by Gauss-Legendre in ln T between point-dependent bounds."""
    nT = len(xT)
    lo, hi = t_bounds(seq, perm, Yc, pp, w)
    half = 0.5 * (hi - lo)
    lnT = (lo + half)[:, None] + half[:, None] * xT[None, :]
    Tm = np.exp(lnT)
    wTm = half[:, None] * wT[None, :] * Tm
    Nc = Yc.shape[1]
    Tf = Tm.ravel()
    P = params(perm, Tf, np.repeat(Yc, nT, axis=1))
    d = density(seq, typ, P, pp, w, n).reshape(Nc, nT)
    jac = Yc[0] ** 3 * Yc[1] ** 2 * Yc[2]
    return (d * wTm * Tm ** 4).sum(1) * jac


def sector(seq, typ, perm, pp, w, n, ny=12, nT=40, eps=1e-4, chunk=6000, raw=0):
    """raw = m > 0: no subtraction; the divergent direction is mapped y = r^m (direct integral, needs Re n < 0)."""
    kd = div_dir(seq, perm)
    r, wr = roots_legendre(ny); r = 0.5 * (r + 1); wr = 0.5 * wr
    yn = r ** 2; wy = 2 * r * wr                       # y = r^2
    xT, wT = roots_legendre(nT)
    idx = np.array(list(itertools.product(*[np.arange(ny)] * 4))).T     # (4, ny^4)
    Y = yn[idx]; WY = np.prod(wy[idx], axis=0)
    if raw and kd is not None:
        k = kd - 1
        ym = r ** raw; wym = raw * r ** (raw - 1) * wr
        Y[k] = ym[idx[k]]
        WY = np.prod([wy[idx[j]] if j != k else wym[idx[j]] for j in range(4)], axis=0)
        kd = None
    out = {'bulk': 0j, 'g0': 0j, 'kd': kd}
    ex = 1 + n / 2
    if kd is not None:
        k = kd - 1
        # g0 on the reduced grid (other variables), cached for the subtraction
        others = [j for j in range(4) if j != k]
        ridx = np.array(list(itertools.product(*[np.arange(ny)] * 3))).T
        Yr = np.empty((4, ridx.shape[1])); Wr = np.ones(ridx.shape[1])
        for a, j in enumerate(others):
            Yr[j] = yn[ridx[a]]; Wr = Wr * wy[ridx[a]]
        g0r = np.zeros(ridx.shape[1], complex)
        for c0 in range(0, Yr.shape[1], chunk):
            gs = []
            for f in (1, 2, 4):
                Ye = Yr[:, c0:c0 + chunk].copy(); Ye[k] = eps * f
                gs.append(_tint(seq, typ, perm, Ye, pp, w, n, xT, wT) * (eps * f) ** ex)
            g0r[c0:c0 + chunk] = (8 * gs[0] - 6 * gs[1] + gs[2]) / 3
        out['g0'] = np.sum(g0r * Wr)
        # map full-grid points to reduced-grid index
        mult = np.array([ny ** (2 - a) for a in range(3)])
        rpos = sum(idx[j] * mult[a] for a, j in enumerate(others))
    for c0 in range(0, Y.shape[1], chunk):
        Yc = Y[:, c0:c0 + chunk]; Wc = WY[c0:c0 + chunk]
        I_y = _tint(seq, typ, perm, Yc, pp, w, n, xT, wT)
        if kd is None:
            out['bulk'] += np.sum(I_y * Wc)
        else:
            yk = Yc[k]
            g0 = g0r[rpos[c0:c0 + chunk]]
            out['bulk'] += np.sum((I_y * yk ** ex - g0) * yk ** (-ex) * Wc)
    return out


def total(seq, typ, pp, w, n, **kw):
    """Sum over sectors.  Returns dict: bulk (sum), g0 (sum).  kw: ny, nT, eps, raw."""
    res = {'bulk': 0j, 'g0': 0j}
    for perm in PERMS:
        o = sector(seq, typ, perm, pp, w, n, **kw)
        res['bulk'] += o['bulk']; res['g0'] += o['g0']
    return res


def value(res, n):
    """int = bulk - (2/n) g0 (exact at n)."""
    return res['bulk'] - 2.0 / n * res['g0']
