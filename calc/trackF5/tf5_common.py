"""Track F5: the K-hat = 0 odd sector of theory B.  Common building blocks.

Reuses from calc/trackF4/tf4_common.py only the 4D gamma-trace tensors, the simplex rule and the explicit transverse
matrices (used solely as an independent check of the closed forms below, in p1).

Transverse chain (one closed fermion loop with three photon insertions E_i = E(khat_i) = exp(i khat_i.xhat)):
    Str[(-1)^F  E1 X1 h1  E2 X2 h2  E3 X3 h3],   h_i = exp(-t_i H),  X_i in {1, DD}, u_i = exp(-2 w t_i), Q = u1 u2 u3.
Closed forms (derived in s0_derive.py with sympy, coherent-state BCH; checked against explicit matrices in p1):
    m0   = exp[ -(1+Q)/(1-Q) Khat^2/(4w) + sum_{i<j} (khat_i.khat_j/2w) f_ij ],   Khat = sum_i khat_i,
           f_12 = (1-u1)(1-u2 u3)/(1-Q),  f_23 = (1-u2)(1-u3 u1)/(1-Q),  f_13 = (1-u3)(1-u1 u2)/(1-Q)
    DD at positions (1,2): m0 * P12,  P12 = -u1 u2 [u3 (Khat^2 - 2 Khat.khat_2) + khat_1.khat_3 (1-u3)^2]/(1-Q)^2
                   (1,3):        P13 = +u1 u3 [u2 (Khat^2 - 2 Khat.khat_1) + khat_2.khat_3 (1-u2)^2]/(1-Q)^2
                   (2,3):        P23 = -u2 u3 [u1 (Khat^2 - 2 Khat.khat_3) + khat_1.khat_2 (1-u1)^2]/(1-Q)^2
Everything depends on the khat's only through their Gram matrix and is independent of n (directions orthogonal to all
khat's give 1 for m0 and 0 for a single-direction DD pair).
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'trackF4'))
import numpy as np
from tf4_common import T4, T6, EPS, simplex_rule, Transverse   # noqa: F401


def gram(kh):
    kh = np.asarray(kh, float)
    return kh @ kh.T


def transverse_factors(G, w, t1, t2, t3, return_expo=False):
    """G: 3x3 Gram matrix of khat_1..3.  t_i arrays (same shape).  Returns m0, P12, P13, P23 (P's are ratios to m0)."""
    u1, u2, u3 = np.exp(-2 * w * t1), np.exp(-2 * w * t2), np.exp(-2 * w * t3)
    Q = u1 * u2 * u3
    omQ = -np.expm1(-2 * w * (t1 + t2 + t3))
    om1, om2, om3 = -np.expm1(-2 * w * t1), -np.expm1(-2 * w * t2), -np.expm1(-2 * w * t3)
    om23, om31, om12 = -np.expm1(-2 * w * (t2 + t3)), -np.expm1(-2 * w * (t3 + t1)), -np.expm1(-2 * w * (t1 + t2))
    K2 = G.sum()
    KK = G.sum(0)          # Khat.khat_i
    coth = (1 + Q) / omQ
    f12, f23, f13 = om1 * om23 / omQ, om2 * om31 / omQ, om3 * om12 / omQ
    expo = -coth * K2 / (4 * w) + (G[0, 1] * f12 + G[1, 2] * f23 + G[0, 2] * f13) / (2 * w)
    m0 = np.exp(expo)
    if return_expo:
        return expo
    d2 = omQ**2
    P12 = -u1 * u2 * (u3 * (K2 - 2 * KK[1]) + G[0, 2] * om3**2) / d2
    P13 = +u1 * u3 * (u2 * (K2 - 2 * KK[0]) + G[1, 2] * om2**2) / d2
    P23 = -u2 * u3 * (u1 * (K2 - 2 * KK[2]) + G[0, 1] * om1**2) / d2
    return m0, P12, P13, P23


def dlogm0_dt(G, w, t1, t2, t3, eps=1e-6):
    """d log m0 / d t_p (p = 1, 2, 3) by central differences of the exponent in t (used only for the H insertion
    in the bulk Ward-identity check; H at position p = -d/dt_p)."""
    out = []
    for p in range(3):
        ts = [t1, t2, t3]
        tp = [t.copy() if isinstance(t, np.ndarray) else t for t in ts]
        tm = [t.copy() if isinstance(t, np.ndarray) else t for t in ts]
        h = eps * np.maximum(ts[p], 1e-300)
        tp[p] = ts[p] + h
        tm[p] = ts[p] - h
        lp = transverse_factors(G, w, *tp, return_expo=True)
        lm = transverse_factors(G, w, *tm, return_expo=True)
        out.append((lp - lm) / (2 * h))
    return out
