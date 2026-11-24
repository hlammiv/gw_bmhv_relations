"""v5: rotation/reflection control of the Khat = 0 box with bulk legs (cf. the F10 u2 rotation instability of the planar
Khat = 0 triangle, fixed there by KSNAP).  Z3 (three bulk legs, planar) and Z4 (four bulk legs, three directions) at
omega = q = 1, box order 6:  the box A, k_j.A, khat_j.U_j and Delta_j on every leg must be invariant (to rounding) under a
rotation by 0.7 rad, a reflection, and an embedding into three directions followed by a 3D rotation.
Usage: python3 v5_rot.py [order] [Z3|Z4|both]
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from tf11_common import tc, amp, box_r, check, finish

tc.TSUB = 4
order = int(sys.argv[1]) if len(sys.argv) > 1 else 6
which = sys.argv[2] if len(sys.argv) > 2 else 'Z3'
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
r0 = box_r(kb)
N_ = None


def pieces(kh, w=1.0):
    A = amp(r0, kh, w, order=order)
    out = []
    for j in range(1, 5):
        sh = j - 1
        r = np.roll(r0, -sh, axis=0); khr = np.roll(kh, -sh, axis=0)
        Ar = np.transpose(A, list(np.roll(np.arange(4), -sh)))
        kA = np.tensordot(r[-1] - r[0], Ar, axes=(0, 0))
        kU = np.zeros_like(kA)
        for a in range(khr.shape[1]):
            if khr[0, a] != 0:
                kU = kU + khr[0, a] * amp(r, khr, w, pol=[a, N_, N_, N_], order=order)
        khA = np.vstack([khr[1:-1], khr[-1] + khr[0]]); rA = np.vstack([r[1:-1], r[0]])
        khB = np.vstack([khr[0] + khr[1], khr[2:]]); rB = r[1:]
        ct = -1j * (amp(rA, khA, w) - amp(rB, khB, w))
        out.append((kA + kU - ct, kA, kU))
    return A, out


def rot2(t):
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


def rot3(th, ph):
    a = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1.0]])
    b = np.array([[1.0, 0, 0], [0, np.cos(ph), -np.sin(ph)], [0, np.sin(ph), np.cos(ph)]])
    return b @ a


cfgs = []
if which in ('Z3', 'both'):
    kh3 = np.array([[1.0, 0.2], [-0.3, 0.9], [0.0, 0.0], [-0.7, -1.1]])
    e3 = np.zeros((4, 3)); e3[:, :2] = kh3
    cfgs.append(('Z3 planar', kh3, [('rot 0.7', kh3 @ rot2(0.7).T), ('reflect', kh3 * np.array([1.0, -1.0])),
                                   ('3-dir embed + rot', e3 @ rot3(0.7, 0.4).T)]))
if which in ('Z4', 'both'):
    kh4 = np.array([[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [-0.6, -0.7, -0.2]])
    cfgs.append(('Z4 3-dir', kh4, [('rot (0.7, 0.4)', kh4 @ rot3(0.7, 0.4).T), ('reflect', kh4 * np.array([1.0, -1.0, 1.0]))]))

for name, kh, variants in cfgs:
    t0 = time.time()
    A0, P0 = pieces(kh)
    sz = np.abs(P0[0][0]).max()
    print(f'{name}, order {order}: |A| = {np.abs(A0).max():.6e}; k_j.A/|Delta| (max) = '
          + ', '.join(f'{np.abs(p[1]).max()/sz:.6f}' for p in P0) + f'  [{time.time()-t0:.0f}s]', flush=True)
    for vname, khv in variants:
        t0 = time.time()
        A1, P1 = pieces(khv)
        dA = np.abs(A1 - A0).max() / np.abs(A0).max()
        dk = max(np.abs(P1[j][1] - P0[j][1]).max() for j in range(4)) / sz
        dU = max(np.abs(P1[j][2] - P0[j][2]).max() for j in range(4)) / sz
        dD = max(np.abs(P1[j][0] - P0[j][0]).max() for j in range(4)) / sz
        print(f'  {vname:18s}: dA/|A| = {dA:.1e}, d(k.A) = {dk:.1e}, d(khat.U) = {dU:.1e}, dDelta = {dD:.1e} (units |Delta|)  [{time.time()-t0:.0f}s]', flush=True)
        check(f'{name} {vname}: box, k.A, khat.U, Delta invariant', max(dA, dk, dU, dD) < 1e-8, f'{max(dA, dk, dU, dD):.1e}')
finish()
