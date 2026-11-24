"""Track F3: 4D Dirac numerators after the Gaussian 4D loop integral, as matrix polynomials.

Proper times: s (photon), t1 (fermion q = p - l), t2 (fermion q' = p' - l); rho = s + t1 + t2,
alpha = t1/rho, beta = t2/rho, r = 1/rho.  l = l0 + y, l0 = alpha p + beta p', q = Q1 - y, q' = Q2 - y,
Q1 = (1-alpha) p - beta p', Q2 = -alpha p + (1-beta) p';  <y_a y_b> = delta_ab r/2 (4D, exact Wick).
A matrix polynomial PM is a dict {(i, j, m): 4x4 complex array} for alpha^i beta^j r^m.
Euclidean hermitian gammas of tf2_common (checked there); 4D gammas commute with transverse operators
(unconstrained notation of trackF.tex Sec. 5.2).
"""
import itertools
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'trackF2'))
import numpy as np
from tf2_common import GAM, G5, PR, sl

ID4 = np.eye(4, dtype=complex)


def pm_const(M):
    return {(0, 0, 0): np.array(M, complex)}


def pm_mul(A, B):
    out = {}
    for ka, va in A.items():
        for kb, vb in B.items():
            k = (ka[0] + kb[0], ka[1] + kb[1], ka[2] + kb[2])
            out[k] = out.get(k, 0) + va @ vb
    return out


def pm_add(A, B, c=1.0):
    out = {k: v.copy() for k, v in A.items()}
    for k, v in B.items():
        out[k] = out.get(k, 0) + c * v
    return out


def pm_scale(A, c):
    return {k: c * v for k, v in A.items()}


def slash_lin(p, pp, c0, ca, cb):
    """slash of c0 p + ... : (c0p p + c0pp p') + alpha (cap p + capp p') + beta (...) with c* = (coef of p, coef of p')"""
    out = {}
    for key, (cp, cpp) in (((0, 0, 0), c0), ((1, 0, 0), ca), ((0, 1, 0), cb)):
        v = cp * p + cpp * pp
        if np.any(v != 0):
            out[key] = sl(v).astype(complex)
    return out


def Q1(p, pp): return slash_lin(p, pp, (1, 0), (-1, 0), (0, -1))
def Q2(p, pp): return slash_lin(p, pp, (0, 1), (-1, 0), (0, -1))
def L0(p, pp): return slash_lin(p, pp, (0, 0), (1, 0), (0, 1))


def average(slots):
    """slots: list of lists of alternatives; an alternative is ('M', PM) or ('Y', coeff).  Returns the PM of the
    y-average of the product (exact Gaussian Wick with <y y> = r/2)."""
    total = {}
    for combo in itertools.product(*slots):
        ypos = [i for i, a in enumerate(combo) if a[0] == 'Y']
        if len(ypos) % 2:
            continue
        cy = 1.0
        for i in ypos:
            cy *= combo[i][1]
        # pairings of ypos
        def pairings(lst):
            if not lst:
                yield []
                return
            for k in range(1, len(lst)):
                for rest in pairings(lst[1:k] + lst[k + 1:]):
                    yield [(lst[0], lst[k])] + rest
        npair = len(ypos) // 2
        for prs in pairings(ypos):
            for nus in itertools.product(range(4), repeat=npair):
                assign = {}
                for (i, j), nu in zip(prs, nus):
                    assign[i] = nu; assign[j] = nu
                prod = {(0, 0, npair): ID4 * (cy * 0.5**npair)}
                for i, a in enumerate(combo):
                    if a[0] == 'Y':
                        prod = pm_mul(prod, pm_const(GAM[assign[i]]))
                    else:
                        prod = pm_mul(prod, a[1])
                total = pm_add(total, prod)
    return {k: v for k, v in total.items() if np.max(np.abs(v)) > 1e-15}


def vertex_numerator(p, pp, left, b2, mid, b1, right, mu=None, ym_sign=1):
    """4D numerator  [left] S'(b2) [mid] S(b1) [right]  averaged over y.
    left/right: 'g' (gamma^nu ... gamma_nu, summed), 'l' (lslash), '1'.  mid: 'gmu' (gamma^mu) or '1'.
    S(0) = -i qslash, S(1) = 1."""
    def S(b, Q):
        if b:
            return [('M', pm_const(ID4))]
        return [('M', pm_scale(Q, -1j)), ('Y', 1j)]          # -i (Q - y)slash
    q1, q2, l0 = Q1(p, pp), Q2(p, pp), L0(p, pp)
    def outer(x):
        if x == 'l':
            return [('M', l0), ('Y', 1.0)]
        return [('M', pm_const(ID4))]
    midslot = [('M', pm_const(GAM[mu]))] if mid == 'gmu' else [('M', pm_const(ID4))]
    if left == 'g':
        assert right == 'g'
        tot = {}
        for nu in range(4):
            g = [('M', pm_const(GAM[nu]))]
            tot = pm_add(tot, average([g, S(b2, q2), midslot, S(b1, q1), g]))
        return tot
    return average([outer(left), S(b2, q2), midslot, S(b1, q1), outer(right)])


def sigma_numerator(p, left, b, right):
    """Self-energy 4D numerator with one fermion line: proper times s, t; alpha = t/rho, l0 = alpha p, Q = (1-alpha) p."""
    pp = np.zeros(4)
    q1 = Q1(p, pp)
    l0 = L0(p, pp)
    Sslot = [('M', pm_const(ID4))] if b else [('M', pm_scale(q1, -1j)), ('Y', 1j)]
    def outer(x):
        if x == 'l':
            return [('M', l0), ('Y', 1.0)]
        return [('M', pm_const(ID4))]
    if left == 'g':
        tot = {}
        for nu in range(4):
            g = [('M', pm_const(GAM[nu]))]
            tot = pm_add(tot, average([g, Sslot, g]))
        return tot
    return average([outer(left), Sslot, outer(right)])


def basis_vertex(p, pp):
    """6 structures (times P_R), each a list over mu of 4x4 matrices."""
    P, PP = sl(p), sl(pp)
    B = []
    B.append([GAM[m] for m in range(4)])
    B.append([p[m] * P for m in range(4)])
    B.append([p[m] * PP for m in range(4)])
    B.append([pp[m] * P for m in range(4)])
    B.append([pp[m] * PP for m in range(4)])
    B.append([PP @ GAM[m] @ P for m in range(4)])
    return B


NAMES = ['gamma^mu', 'p^mu pslash', "p^mu p'slash", "p'^mu pslash", "p'^mu p'slash", "p'slash gamma^mu pslash"]


class Projector:
    """least-squares projection of {mu: M_mu} (times P_R) on the 6 structures; residual reported."""
    def __init__(self, p, pp):
        B = basis_vertex(p, pp)
        self.A = np.array([np.concatenate([(b[m] @ PR).ravel() for m in range(4)]) for b in B]).T
        self.pinv = np.linalg.pinv(self.A)
        assert np.linalg.matrix_rank(self.A) == 6

    def __call__(self, Ms):
        v = np.concatenate([(Ms[m] @ PR).ravel() for m in range(4)])
        c = self.pinv @ v
        res = np.max(np.abs(self.A @ c - v)) if np.max(np.abs(v)) > 0 else 0.0
        return c, res
