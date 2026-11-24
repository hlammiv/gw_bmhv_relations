"""Track F11 (J1b): the Khat = 0 odd box with bulk legs, and ray limits of the transversely polarized box.  Common code.

Everything is evaluated with the F10 numerical Wick evaluator (calc/trackF10/tf10_common.py, Fock-checked there, u0)
and the F6 all-4D-polarization box (calc/trackF6na/tf6_common.py).  Conventions as F4--F6/F10: Euclidean, hermitian
gammas, tr[g5 g g g g] = 4 eps, odd part = (1/2) tr4[g5 ...] Str[(-1)^F ...], C = i/(12 pi^2) per triangle leg.

Colour-ordered bulk Ward identity on leg 1 (F10 eq. wi), any polarizations p_i of the other legs:
    k_1mu A^{mu p2 p3 p4} + khat_1a A^{a p2 p3 p4} = -i [ A_3(2, 3, 4+1) - A_3(1+2, 3, 4) ]  + Delta_1,
Delta_1 = 0 exactly for Khat != 0.  For Khat = 0 (all amplitudes defined by the proper-time order, x before T) Delta_1
is the Ward-identity DEFECT; at khat = 0 it is the 4D proper-time defect (F6 'Locality': +-(1/48 pi^2) eps k_1 per
ordering).
"""
import os, sys
import numpy as np
_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, '..', 'trackF10'))
import tf10_common as tc          # noqa: E402
from tf10_common import amp, box_r, EPS   # noqa: E402,F401

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)


def finish():
    print('\nFAILURES:', fails if fails else 'none', flush=True)
    raise SystemExit(1 if fails else 0)


def wi_leg1(r, kh, w, pol, order, tri_order=None):
    """Bulk Ward identity on leg 1 of the colour-ordered box (cyclic order 1..4).  pol[0] ignored (contracted leg).
    Returns (k.A, khat.U, contact), tensors over the 4D-polarized legs among 2..4."""
    N = len(r); d = kh.shape[1]
    k1 = r[-1] - r[0]
    p = list(pol); p[0] = None
    A = amp(r, kh, w, pol=p, order=order)
    kA = np.tensordot(k1, A, axes=(0, 0))
    kU = 0.0
    for a in range(d):
        if kh[0, a] != 0:
            p[0] = a
            kU = kU + kh[0, a] * amp(r, kh, w, pol=p, order=order)
    ptri = list(pol[1:])
    khA = np.vstack([kh[1:-1], kh[-1] + kh[0]]); rA = np.vstack([r[1:-1], r[0]])
    khB = np.vstack([kh[0] + kh[1], kh[2:]]); rB = r[1:]
    rhs = -1j * (amp(rA, khA, w, pol=ptri, order=tri_order) - amp(rB, khB, w, pol=ptri, order=tri_order))
    return kA, kU, rhs


def wi(leg, r, kh, w, pol, order, tri_order=None):
    sh = leg - 1
    return wi_leg1(np.roll(r, -sh, axis=0), np.roll(kh, -sh, axis=0), w, pol[sh:] + pol[:sh], order, tri_order)


def epsv(k):
    """eps^{nu rho sigma alpha} k_alpha (rank-3 tensor)."""
    return np.einsum('xyza,a->xyz', EPS, k)


def proj3(M, k):
    """coefficient c of M = c eps^{..alpha} k_alpha and relative residual."""
    E = epsv(k); c = np.sum(M * E) / np.sum(E * E)
    return c, np.linalg.norm(M - c * E) / (abs(c) * np.linalg.norm(E) + 1e-300)


def fit3(M, ks):
    """least-squares fit M = sum_i c_i eps^{..alpha} k_{i alpha} over the vectors ks (independent); returns c, residual."""
    B = np.array([epsv(k).ravel() for k in ks]).T
    c, *_ = np.linalg.lstsq(B.astype(complex), M.ravel(), rcond=None)
    res = np.linalg.norm(M.ravel() - B @ c) / (np.linalg.norm(M.ravel()) + 1e-300)
    return c, res
