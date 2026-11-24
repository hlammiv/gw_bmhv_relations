"""v6 (referee F13, item 6): small-T cutoff independence of the Khat = 0 contact triangles with a transversely
polarized spectator leg, and of the spectator defects built from them.

At Khat = 0 the weight m0 -> 1 as T -> 0, so nothing regulates small T; the c-spectator contact triangles have a
T^0 integrand in d(ln T) at small T, and the x-integrated coefficient of that term must vanish for the numbers to be
independent of the lower end u_min of the ln T grid (default u in [-32, 32), step 0.05 * TSUB).  Test: recompute the
contact terms of the spectator cases of v1 (Z1 leg 3, Z2 leg 2; leg 1 transverse; omega = q = 1) with the ln T grid cut
at u_min = -32, -24, -16, -12 and compare.  A non-vanishing T^0 coefficient c would shift the result by c * du_min.
Usage: python3 v6_tcut.py   (one thread, < 1 min).
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from tf11_common import tc, amp, box_r, check, finish

tc.TSUB = 4
N_ = None
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
r0 = box_r(kb)
TG0, DUG0 = tc.TGRID.copy(), tc.DUG


def contact(r, kh, w, pol):
    ptri = list(pol[1:])
    khA = np.vstack([kh[1:-1], kh[-1] + kh[0]]); rA = np.vstack([r[1:-1], r[0]])
    khB = np.vstack([kh[0] + kh[1], kh[2:]]); rB = r[1:]
    return amp(rA, khA, w, pol=ptri), amp(rB, khB, w, pol=ptri)


cases = [('Z1 leg 3 contracted, leg 1 transverse', np.array([[1.0], [-1.0], [0.0], [0.0]]), 3, [0, N_, N_, N_]),
         ('Z2 leg 2 contracted, leg 1 transverse', np.array([[1.0], [0.0], [-1.0], [0.0]]), 2, [0, N_, N_, N_])]
for name, kh, j, pol in cases:
    sh = j - 1
    r = np.roll(r0, -sh, axis=0); khr = np.roll(kh, -sh, axis=0); polr = list(pol[sh:] + pol[:sh])
    res = {}
    for umin in (-32.0, -24.0, -16.0, -12.0):
        t0 = time.time()
        m = np.log(TG0) >= umin - 1e-9
        tc.TGRID = TG0[m]
        res[umin] = contact(r, khr, 1.0, polr)
        tc.TGRID = TG0
        print(f'  {name}: u_min = {umin:6.1f}: |tri A| = {np.abs(res[umin][0]).max():.6e}, |tri B| = {np.abs(res[umin][1]).max():.6e} [{time.time()-t0:.0f}s]', flush=True)
    ref = res[-32.0]
    for umin in (-24.0, -16.0, -12.0):
        dA = np.abs(res[umin][0] - ref[0]).max() / max(np.abs(ref[0]).max(), 1e-300)
        dB = np.abs(res[umin][1] - ref[1]).max() / max(np.abs(ref[1]).max(), 1e-300)
        print(f'    u_min {umin:6.1f} vs -32: rel. change tri A {dA:.1e}, tri B {dB:.1e}')
    d16 = max(np.abs(res[-16.0][k] - ref[k]).max() / np.abs(ref[k]).max() for k in (0, 1))
    check(f'{name}: contact triangles independent of the small-T cutoff (u_min = -16 vs -32)', d16 < 1e-6, f'{d16:.1e}')
finish()
