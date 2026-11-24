"""r1: bulk-leg Ward identity of the odd abelian colour-ordered box, independent code (rc.py: Mehler/JW transverse
factors, own Dirac traces, own Feynman-parameter rule).  Same 4D momenta and khat configurations as the worker's
u1 (so magnitudes can be compared), plus an extra orthogonal transverse direction as an n-independence test.
Usage: python3 r1_box_wi.py CONFIG n1 [n2 ...]"""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import rc

cfg = sys.argv[1]
only = int(sys.argv[2])                      # case index, -1 = all
ns = [int(a) for a in sys.argv[3:]] or [8, 12]
w = 1.0
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
r0 = rc.legs_r(kb)


def wi_leg1(r, kh, pol, n):
    N, d = kh.shape
    k1 = r[-1] - r[0]
    p = list(pol); p[0] = None
    A = rc.amp(r, kh, w, pol=p, n=n)
    kA = np.tensordot(k1, A, axes=(0, 0))
    kU = 0
    for a in range(d):
        if kh[0, a] != 0:
            p[0] = a
            kU = kU + kh[0, a] * rc.amp(r, kh, w, pol=p, n=n)
    pt = list(pol[1:])
    # term 1: slots (V2, r2), (V3, r3), (V4 E1, r1);  term 2: (E1 V2, r2), (V3, r3), (V4, r4)
    T1 = rc.amp(np.vstack([r[1:-1], r[0]]), np.vstack([kh[1:-1], kh[-1] + kh[0]]), w, pol=pt, n=max(n, 20))
    T2 = rc.amp(r[1:], np.vstack([kh[0] + kh[1], kh[2:]]), w, pol=pt, n=max(n, 20))
    return kA, kU, -1j * (T1 - T2), A


def wi(leg, kh, pol, n):
    sh = leg - 1
    return wi_leg1(np.roll(r0, -sh, axis=0), np.roll(kh, -sh, axis=0), pol[sh:] + pol[:sh], n)


CFG = {
    'B1': ([[0.9], [0], [0], [0]], [(1, [None] * 4), (2, [0, None, None, None])]),
    'B1x': ([[0.9, 0], [0, 0], [0, 0], [0, 0]], [(1, [None] * 4), (2, [0, None, None, None]), (1, [None, 1, None, None])]),
    'B2': ([[0.8, 0.3], [-0.2, 0.7], [0, 0], [0, 0]], [(1, [None] * 4), (2, [None] * 4), (1, [None, 0, None, None]),
                                                     (1, [None, 1, None, None])]),
    'B3': ([[0.8, 0.3], [0, 0], [-0.2, 0.7], [0, 0]], [(1, [None] * 4), (1, [None, None, 1, None])]),
    'B4': ([[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [0.2, 0.3, 0.3]], [(1, [None] * 4)]),
}
kh, cases = CFG[cfg]
kh = np.asarray(kh, float)
print(f'{cfg}: khat = {kh.tolist()}  Khat = {kh.sum(0).tolist()}  omega = {w}', flush=True)
for ic, (leg, pol) in enumerate(cases):
    if only >= 0 and ic != only:
        continue
    prev = None
    for n in ns:
        t0 = time.time()
        kA, kU, rhs, A = wi(leg, kh, pol, n)
        nrm = max(np.abs(kA).max(), np.abs(np.asarray(kU)).max(), np.abs(rhs).max())
        dev = np.abs(kA + kU - rhs).max() / nrm
        chg = '' if prev is None else f'  change of k.A vs previous n: {np.abs(kA - prev).max() / np.abs(kA).max():.1e}'
        prev = kA
        print(f'  leg {leg} pol {pol} n={n}: |k.A| = {np.abs(kA).max():.4e}  |khat.U| = {np.abs(np.asarray(kU)).max():.4e}'
              f'  |contact| = {np.abs(rhs).max():.4e}  WI rel dev = {dev:.1e}{chg}  [{time.time() - t0:.0f}s]', flush=True)
