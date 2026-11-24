"""w1 (J1c): Khat = 0 colour-ordered odd BOX with FOUR bulk legs (Z4: all khat_i != 0, sum khat_i = 0, three
transverse directions) -- Ward-identity defect on every leg against the 4D proper-time defect (1/48 pi^2) eps k_j,
and the defect with a transversely polarized spectator leg.  Worker evaluator (F10 Wick evaluator + F6 box, through
calc/trackF11/tf11_common.py); same definitions as calc/trackF11/v1_box_k0.py (Delta_j, contact_j, rotation by
cyclicity), which this script reuses verbatim except that it runs one (omega, q) point or one spectator case per call
(so that the work splits into independent single-thread jobs).

    Delta_j = k_j . A + khat_j . U_j - contact_j,  contact_j = -i [A_3(j+1, j+2, j+3 (+) j) - A_3(j (+) j+1, j+2, j+3)].

Usage:
  python3 w1_z4.py pt  OMEGA Q  order [order ...]     Z4 defects at one point (and the khat = 0 reference per order)
  python3 w1_z4.py spec CASE    order [order ...]     CASE = s1 (leg 1 contracted, leg 2 transverse dir 2)
                                                             s3 (leg 3 contracted, leg 1 transverse dir 0)
  KH = Z4 (default; three directions, F11's configuration) or set F12_CFG=Z4b (a second four-leg pattern, 3 dir).
Prints one 'RESULT' line per order with the numbers used by the note.
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'trackF11'))
import numpy as np
from tf11_common import tc, amp, box_r, fit3   # noqa: E402

tc.TSUB = 4           # log-T step 0.2 (as F11 v1)
N_ = None
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
r0 = box_r(kb)
CFG = os.environ.get('F12_CFG', 'Z4')
V4 = {'Z4': np.array([[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [-0.6, -0.7, -0.2]]),
      'Z4b': np.array([[0.7, -0.3, 0.2], [0.1, 0.5, -0.6], [-0.4, 0.3, 0.5], [-0.4, -0.5, -0.1]])}[CFG]
assert np.all(np.abs(V4.sum(0)) < 1e-15)


def rolled(r, kh, pol, j):
    sh = j - 1
    return np.roll(r, -sh, axis=0), np.roll(kh, -sh, axis=0), list(pol[sh:] + pol[:sh])


def contact(r, kh, w, pol):
    ptri = list(pol[1:])
    khA = np.vstack([kh[1:-1], kh[-1] + kh[0]]); rA = np.vstack([r[1:-1], r[0]])
    khB = np.vstack([kh[0] + kh[1], kh[2:]]); rB = r[1:]
    return -1j * (amp(rA, khA, w, pol=ptri) - amp(rB, khB, w, pol=ptri))


def defects_4d(kh, w, order):
    A = amp(r0, kh, w, order=order)
    out = []
    for j in range(1, 5):
        r, khr, _ = rolled(r0, kh, [N_] * 4, j)
        Ar = np.transpose(A, list(np.roll(np.arange(4), -(j - 1))))
        kA = np.tensordot(r[-1] - r[0], Ar, axes=(0, 0))
        kU = np.zeros_like(kA)
        for a in range(khr.shape[1]):
            if khr[0, a] != 0:
                kU = kU + khr[0, a] * amp(r, khr, w, pol=[a, N_, N_, N_], order=order)
        ct = contact(r, khr, w, [N_] * 4)
        out.append((kA + kU - ct, kA, kU, ct))
    return out, A


def defect_pol(kh, w, j, pol, order):
    r, khr, polr = rolled(r0, kh, pol, j)
    p = list(polr); p[0] = None
    A = amp(r, khr, w, pol=p, order=order)
    kA = np.tensordot(r[-1] - r[0], A, axes=(0, 0))
    kU = 0.0
    for a in range(khr.shape[1]):
        if khr[0, a] != 0:
            p[0] = a
            kU = kU + khr[0, a] * amp(r, khr, w, pol=p, order=order)
    ct = contact(r, khr, w, polr)
    return kA + kU - ct, kA, kU, ct


mode = sys.argv[1]
print(f'w1_z4 {CFG}: khat_i = q *', V4.tolist(), flush=True)
if mode == 'pt':
    w, q = float(sys.argv[2]), float(sys.argv[3]); orders = [int(x) for x in sys.argv[4:]]
    for o in orders:
        t0 = time.time()
        D0, A0 = defects_4d(np.zeros((4, 1)), 1.0, o)
        cs = [fit3(D0[j][0], [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]])[0] * 48 * np.pi**2 for j in range(4)]
        t1 = time.time()
        Ds, A = defects_4d(q * V4, w, o)
        devs = [np.abs(Ds[j][0] - D0[j][0]).max() / np.abs(D0[j][0]).max() for j in range(4)]
        sz = np.abs(D0[0][0]).max()
        dA = max(np.abs(Ds[j][1] - D0[j][1]).max() for j in range(4)) / sz
        kU = max(np.abs(Ds[j][2]).max() for j in range(4)) / sz
        cz = [fit3(Ds[j][0], [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]]) for j in range(4)]
        print(f'RESULT {CFG} w={w} q={q} order={o}: ref 48pi^2 c1 = ' + ', '.join(f'{c[0].real:.7f}' for c in cs)
              + '; dev_j = ' + ', '.join(f'{d:.2e}' for d in devs)
              + '; 48pi^2 (c1,c2,c3) = ' + '; '.join(f'({(c*48*np.pi**2)[0].real:+.6f},{(c*48*np.pi**2)[1].real:+.1e},{(c*48*np.pi**2)[2].real:+.1e}) res {res:.0e}' for c, res in cz)
              + f'; |dk.A| = {dA:.3f}, |khat.U| = {kU:.3f}, |A-A4D|/|A4D| = {np.abs(A - A0).max()/np.abs(A0).max():.3f}'
              + f'  [ref {t1-t0:.0f}s, pt {time.time()-t1:.0f}s]', flush=True)
elif mode == 'spec':
    case = sys.argv[2]; orders = [int(x) for x in sys.argv[3:]]
    j, pol, what = {'s1': (1, [N_, 2, N_, N_], 'leg 1 (bulk) contracted, leg 2 transverse dir 2'),
                    's3': (3, [0, N_, N_, N_], 'leg 3 (bulk) contracted, leg 1 transverse dir 0')}[case]
    for o in orders:
        t0 = time.time()
        D0, _ = defects_4d(np.zeros((4, 1)), 1.0, o)
        sz = np.abs(D0[0][0]).max()
        D, kA, kU, ct = defect_pol(V4, 1.0, j, pol, o)
        print(f'RESULT {CFG} spec {case} ({what}) w=1 q=1 order={o}: |Delta|/|Delta4D| = {np.abs(D).max()/sz:.2e}'
              f' (|k.A| {np.abs(kA).max()/sz:.3f}, |khat.U| {np.abs(np.asarray(kU)).max()/sz:.3f}, |contact| {np.abs(ct).max()/sz:.3f})'
              f'  [{time.time()-t0:.0f}s]', flush=True)
else:
    raise SystemExit('mode?')
