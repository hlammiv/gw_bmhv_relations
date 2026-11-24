"""Track F3: proper-time quadrature for the assembled terms of tf3_vertex.

Tensor grid in log proper times (s, t1, t2) [vertex] or (s, t) [self-energy]: v = ln t in [vlo, vhi], Gauss-Legendre
panels.  measure ds dt1 dt2 = s t1 t2 dv1 dv2 dv3.  'combos' = list of (coefficient, parameter dict) evaluated on the
same grid, so that differences (e.g. Lambda(khat_e) - e^{-kk/2} Lambda(0)) are integrated pointwise.
Returns Feynman part F and gauge part G (per unit -(1-xi)), as dicts term-summed into matrices:
vertex: list over mu of 4x4 (mid = gamma^mu) or [4x4] (external transverse polarization); sigma: [4x4].
"""
import numpy as np


def gl_panels(vlo, vhi, width=2.0, m=8, core=(-8.0, 6.0), tailw=4.0):
    """GL panels of the given width on the core interval, wider panels (tailw) outside it."""
    x, wgt = np.polynomial.legendre.leggauss(m)
    lo, hi = max(vlo, core[0]), min(vhi, core[1])
    left = np.arange(lo, vlo - 1e-12, -tailw)[::-1]
    if left[0] > vlo: left = np.append(vlo, left)
    mid = np.arange(lo, hi + 1e-12, width)
    if mid[-1] < hi: mid = np.append(mid, hi)
    right = np.arange(hi, vhi + 1e-12, tailw)
    if right[-1] < vhi: right = np.append(right, vhi)
    edges = np.unique(np.concatenate([left, mid, right]))
    V, Wt = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        V.append((b - a) / 2 * x + (a + b) / 2); Wt.append((b - a) / 2 * wgt)
    return np.concatenate(V), np.concatenate(Wt)


def tau(t, w):
    return -np.expm1(-2 * w * t) / (2 * w)


def vertex_integrate(Num, combos, vlo=-40.0, vhi=30.0, width=2.0, m=8, tailw=4.0):
    v, wv = gl_panels(vlo, vhi, width, m, tailw=tailw)
    tt = np.exp(v); jw = wv * tt                        # dt = t dv
    p, pp = Num.p, Num.pp
    p2, pp2, k2 = p @ p, pp @ pp, (pp - p) @ (pp - p)
    T1, T2 = np.meshgrid(tt, tt, indexing='ij'); J12 = np.outer(jw, jw)
    nmu = len(Num.terms[0]['pm'])
    resF = [np.zeros((4, 4), complex) for _ in range(nmu)]; resG = [np.zeros((4, 4), complex) for _ in range(nmu)]
    for t in Num.terms:
        t['I'] = {}
    for i_s, s in enumerate(tt):
        rho = s + T1 + T2; al = T1 / rho; be = T2 / rho; r = 1 / rho
        Delta = (s * T1 * p2 + s * T2 * pp2 + T1 * T2 * k2) / rho
        base = -np.exp(-Delta) / rho**2 * J12 * jw[i_s]
        cache = []
        for cf, par in combos:
            w = par['w']; uu1 = -np.expm1(-2 * w * T1); uu2 = -np.expm1(-2 * w * T2)   # e_i = 1 - u_i
            sg = s + tau(T1 + T2, w)
            cache.append((cf, par, uu1, uu2, sg, sg**(-par['n'] / 2)))
        for t in Num.terms:
            val = 0
            for cf, par, uu1, uu2, sg, sgn in cache:
                val = val + cf * sgn * t['f'](uu1, uu2, par['w'], sg, par['kk'], par['n'], par['YR'], par['YL'], par['YLR'])
            val = val * base
            if t['wt'] == 'G':
                val = val * s
            for key in t['pm'][0].keys() | set().union(*[set(x.keys()) for x in t['pm']]):
                i, j, mm = key
                t['I'][key] = t['I'].get(key, 0) + np.sum(val * al**i * be**j * r**mm)
    for t in Num.terms:
        res = resF if t['wt'] == 'F' else resG
        for imu, pmd in enumerate(t['pm']):
            for key, M in pmd.items():
                res[imu] += t['I'][key] * M
    return resF, resG


def sigma_integrate(Num, combos, vlo=-40.0, vhi=30.0, width=2.0, m=8, tailw=4.0):
    v, wv = gl_panels(vlo, vhi, width, m, tailw=tailw)
    tt = np.exp(v); jw = wv * tt
    p = Num.p; p2 = p @ p
    S, Tt = np.meshgrid(tt, tt, indexing='ij'); J = np.outer(jw, jw)
    rho = S + Tt; al = Tt / rho; r = 1 / rho
    Delta = S * Tt * p2 / rho
    base = -np.exp(-Delta) / rho**2 * J
    resF = np.zeros((4, 4), complex); resG = np.zeros((4, 4), complex)
    for t in Num.terms:
        val = 0
        for cf, par in combos:
            w = par['w']; uu = -np.expm1(-2 * w * Tt); sg = S + tau(Tt, w)   # e = 1 - u
            val = val + cf * sg**(-par['n'] / 2) * t['f'](uu, w, sg, par['kk'], par['n'], par['YR'], par['YL'], par['YLR'])
        val = val * base
        if t['wt'] == 'G':
            val = val * S
        for key, M in t['pm'][0].items():
            i, j, mm = key
            I = np.sum(val * al**i * r**mm)
            (resF if t['wt'] == 'F' else resG)[...] += I * M
    return resF, resG
