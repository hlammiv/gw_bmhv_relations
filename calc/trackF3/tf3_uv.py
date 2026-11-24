"""Track F3: small-proper-time (UV) coefficients of the vertex/self-energy integrals.

For any of our integrals  X(n) = int_0^inf drho rho^-1 sig^(-n/2)-weighted h(rho; n)  with
   h(rho; n) = rho * int_simplex [integrand at fixed rho]     (vertex: simplex x1 + x2 + x3 = 1, ds dt1 dt2 = rho^2 drho dx2 dx3)
and h polynomial in the explicit n (h = h0 + n h1 + n^2 h2), the Laurent expansion at n -> 0 is
   X(n) = -2 h0(0)/n  -  2 h1(0)  +  [finite part of the h0 term]  + O(n),
because sig -> rho at rho -> 0.  So
   residue (coefficient of 1/n)              = -2 h0(0),
   'n x 1/n' local term (from explicit n)    = -2 h1(0).
h_j(0) is obtained by evaluating at rho = 1e-6, 1e-7, 1e-8 (corrections are O(rho), checked by the spread).
For the self-energy the 'simplex' is x in (0,1), ds dt = rho drho dx.
"""
import numpy as np
from tf3_integrate import tau


def _simplex(m=48):
    x, w = np.polynomial.legendre.leggauss(m)
    x = (x + 1) / 2; w = w / 2
    S, Z = np.meshgrid(x, x, indexing='ij'); WS = np.outer(w, w)
    return S.ravel(), Z.ravel(), (WS * S).ravel()          # x2 = S z, x3 = S (1-z), dx2 dx3 = S dS dz


def vertex_h(Num, combos, rho, m=48):
    """returns [h0, h1] for F and G parts: each a list over mu of 4x4."""
    S, Z, WS = _simplex(m)
    x2 = S * Z; x3 = S * (1 - Z); x1 = 1 - S
    p, pp = Num.p, Num.pp
    s = x1 * rho; T1 = x2 * rho; T2 = x3 * rho
    Delta = (s * T1 * (p @ p) + s * T2 * (pp @ pp) + T1 * T2 * ((pp - p) @ (pp - p))) / rho
    base = -np.exp(-Delta) * WS * rho              # rho * [rho^2 (measure) * rho^-2 (integrand prefactor)]
    nmu = len(Num.terms[0]['pm'])
    out = {key: [np.zeros((4, 4), complex) for _ in range(nmu)] for key in ('F0', 'F1', 'G0', 'G1')}
    for t in Num.terms:
        vals = []
        for nn in (0.0, 0.5, -0.5, 1.0, -1.0):
            v = 0
            for cf, par in combos:
                w = par['w']; e1 = -np.expm1(-2 * w * T1); e2 = -np.expm1(-2 * w * T2); sg = s + tau(T1 + T2, w)
                v = v + cf * t['f'](e1, e2, w, sg, par['kk'], nn, par['YR'], par['YL'], par['YLR'])
            vals.append(v * base * (s if t['wt'] == 'G' else 1))
        h0 = vals[0]; h1 = (8 * (vals[1] - vals[2]) - (vals[3] - vals[4])) / 6   # d/dn at 0, exact for degree <= 4 in n
        for imu, pmd in enumerate(t['pm']):
            for (i, j, mm), M in pmd.items():
                mono = x2**i * x3**j * rho**(-mm)
                out[t['wt'] + '0'][imu] += np.sum(h0 * mono) * M
                out[t['wt'] + '1'][imu] += np.sum(h1 * mono) * M
    return out


def vertex_uv(Num, combos, rhos=(1e-6, 1e-7, 1e-8), m=48):
    """h_j(0) by evaluation at small rho; returns dict of lists of matrices and the spread between rho values."""
    res = [vertex_h(Num, combos, r, m) for r in rhos]
    spread = max(np.max(np.abs(res[0][k][i] - res[-1][k][i])) for k in res[0] for i in range(len(res[0][k])))
    return res[-1], spread
