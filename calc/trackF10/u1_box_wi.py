"""u1: bulk-leg Ward identities of the one-loop gamma5-odd BOX of theory B (abelian, colour-ordered), computed
explicitly with the transverse vertex c_a E(khat)  (item (a) of J1; F6na checked only khat = 0 legs).

Identity (leg 1 of the cyclic order; any polarizations p_i on the other legs; exact for Khat != 0):
    k_1mu A^{mu p2 p3 p4} + khat_1a A^{a p2 p3 p4} = -i [ A_3(2, 3, 4+1) - A_3(1+2, 3, 4) ],
    A_3(2,3,4+1): r = (r2, r3, r1), khat = (kh2, kh3, kh4 + kh1), pol (p2, p3, p4);
    A_3(1+2,3,4): r = (r2, r3, r4), khat = (kh1 + kh2, kh3, kh4), pol (p2, p3, p4).
Other legs by cyclic rotation (the amplitude is cyclic: every V G commutes with g5 (-1)^F).
The transverse-vertex amplitudes use the c-vertex supertraces of tf10_common (Fock-checked in u0), NOT the
commutator identity, so the test is a genuine check of khat.U.

Configurations:  B1 one bulk leg; B2 two adjacent bulk legs (oblique, 2 directions); B3 two opposite bulk legs;
                 B4 four bulk legs (3 directions).
Usage: python3 u1_box_wi.py PART [order ...]   PART = A (B1, B2) or B (B3, B4); default orders 6 8.
The log-T grid step is 0.1 (tf10_common.TSUB = 2); B1 leg 1 is repeated with step 0.05 as a control.
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
import tf10_common as tc
from tf10_common import amp, box_r

part = sys.argv[1] if len(sys.argv) > 1 else 'A'
orders = [int(x) for x in sys.argv[2:]] or [6, 8]
tc.TSUB = 2
fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

w = 1.0
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
r0 = box_r(kb)


def wi_leg1(r, kh, pol, order):
    """returns (k.A, khat.U, rhs) for leg 1; pol[0] ignored."""
    N = len(r); d = kh.shape[1]
    k1 = r[-1] - r[0]
    p = list(pol); p[0] = None
    A = amp(r, kh, w, pol=p, order=order)
    kA = np.tensordot(k1, A, axes=(0, 0))
    wi_leg1.scale = np.linalg.norm(k1) * np.abs(A).max()
    kU = 0
    for a in range(d):
        if kh[0, a] != 0:
            p[0] = a
            kU = kU + kh[0, a] * amp(r, kh, w, pol=p, order=order)
    ptri = list(pol[1:])
    khA = np.vstack([kh[1:-1], kh[-1] + kh[0]]); rA = np.vstack([r[1:-1], r[0]])
    khB = np.vstack([kh[0] + kh[1], kh[2:]]); rB = r[1:]
    rhs = -1j * (amp(rA, khA, w, pol=ptri) - amp(rB, khB, w, pol=ptri))
    return kA, kU, rhs


def wi(leg, r, kh, pol, order):
    sh = leg - 1
    return wi_leg1(np.roll(r, -sh, axis=0), np.roll(kh, -sh, axis=0), pol[sh:] + pol[:sh], order)


def run(tag, kh, cases):
    kh = np.asarray(kh, float)
    print(f'\n{tag}:  khat = {kh.tolist()},  Khat = {kh.sum(0).tolist()}')
    for (leg, pol, what) in cases:
        devs = []
        for o in orders:
            t0 = time.time()
            kA, kU, rhs = wi(leg, r0, kh, pol, o)
            nrm = max(np.abs(kA).max(), np.abs(np.asarray(kU)).max(), np.abs(rhs).max())
            if nrm < 1e-3 * wi_leg1.scale:          # every term vanishes: normalize by |k| |A|
                nrm = wi_leg1.scale
            devs.append(np.abs(kA + kU - rhs).max() / nrm)
            last = (np.abs(kA).max(), np.abs(np.asarray(kU)).max(), np.abs(rhs).max(), time.time() - t0)
        ok = devs[-1] < 2e-5 and (len(devs) == 1 or devs[-1] < devs[0] or devs[-1] < 1e-8)
        if what.startswith('CONTROL'):
            tc.TSUB = 1
            kA1, kU1, rhs1 = wi(leg, r0, kh, pol, orders[0]); tc.TSUB = 2
            kA2, kU2, rhs2 = wi(leg, r0, kh, pol, orders[0])
            dd = max(np.abs(kA1 - kA2).max(), np.abs(kU1 - kU2).max(), np.abs(rhs1 - rhs2).max()) / nrm
            check(f'{tag} control: log-T step 0.05 vs 0.1 at order {orders[0]}', dd < 1e-11, f'max rel change {dd:.1e}')
        check(f'{tag} WI leg {leg}, pol {pol} ({what})', ok,
              'rel dev at orders ' + ', '.join(f'{o}: {d:.1e}' for o, d in zip(orders, devs))
              + f';  |k.A| = {last[0]:.3e}, |khat.U| = {last[1]:.3e}, |contact| = {last[2]:.3e}, |k||A| = {wi_leg1.scale:.3e}  [{last[3]:.0f}s]')

N_ = None
if part == 'A':
  run('B1 one bulk leg (leg 1)', [[0.9], [0], [0], [0]],
    [(1, [N_, N_, N_, N_], 'CONTROL + bulk leg, transverse vertex'),
     (2, [0, N_, N_, N_], '4D leg, leg 1 transversely polarized'),
     (3, [0, N_, N_, N_], '4D leg, leg 1 transversely polarized'),
     (4, [0, N_, N_, N_], '4D leg, leg 1 transversely polarized')])
  run('B2 two adjacent bulk legs (1, 2)', [[0.8, 0.3], [-0.2, 0.7], [0, 0], [0, 0]],
    [(1, [N_, N_, N_, N_], 'bulk leg; leg 2 4D-polarized'),
     (2, [N_, N_, N_, N_], 'bulk leg; leg 1 4D-polarized'),
     (1, [N_, 0, N_, N_], 'bulk leg; leg 2 transverse, direction 0'),
     (1, [N_, 1, N_, N_], 'bulk leg; leg 2 transverse, direction 1'),
     (3, [0, 1, N_, N_], '4D leg; legs 1, 2 transverse (0, 1)')])
if part == 'B':
  run('B3 two opposite bulk legs (1, 3)', [[0.8, 0.3], [0, 0], [-0.2, 0.7], [0, 0]],
    [(1, [N_, N_, N_, N_], 'bulk leg; leg 3 4D-polarized'),
     (1, [N_, N_, 1, N_], 'bulk leg; leg 3 transverse, direction 1'),
     (3, [0, N_, N_, N_], 'bulk leg; leg 1 transverse, direction 0')])
  run('B4 four bulk legs, three directions', [[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [0.2, 0.3, 0.3]],
    [(1, [N_, N_, N_, N_], 'bulk leg; all others 4D-polarized'),
     (2, [N_, N_, N_, 2], 'bulk leg; leg 4 transverse, direction 2')])

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
