"""r1 (J1c, second code): Khat = 0 colour-ordered odd box with bulk legs, evaluated with the REFEREE code
calc/refF13/rf13.py (own transverse representation: Fock paths + BCH boson kernel; own Dirac matrices; barycentric
Feynman-parameter rule; trapezoid in ln T on [-16, 22]).  Same definitions as calc/refF13/r2_khat0.py:
    Delta_j = k_j . A + khat_j . U_j - contact_j,  contact_j = -i[A3(j+1, j+2, j+3 (+) j) - A3(j (+) j+1, j+2, j+3)].
Adds (i) the four-bulk-leg configurations Z4 (F11's, three directions, worker momenta W) and Y4 (F13's, two
directions, referee momenta M), and (ii) the defect with a transversely polarized spectator leg (contact triangles
then carry that leg's transverse polarization).

Usage:  python3 r1_k0_ref.py pt   CFG MSET n  w,q [w,q ...]
        python3 r1_k0_ref.py spec CFG MSET n  CASE          CASE = j:pol  e.g. 3:0,-,-,-  (leg 3 contracted, leg 1
                                                            transverse dir 0; '-' = 4D polarized), w = q = 1
CFG: Z1 Z2 (one direction), Y3 Y4 (two directions, F13), Z3 (F11, two directions), Z4 (F11, three directions).
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'refF13'))
import numpy as np
import rf13 as R   # noqa: E402

mode, cfg, mset, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
if mset == 'W':
    kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]])
else:
    kb = np.array([[-0.6, 0.25, 0.4, 0.15], [0.2, -0.7, 0.1, 0.45], [0.35, 0.3, -0.5, -0.2]])
kb = np.vstack([kb, -kb.sum(0)])
r0 = R.legs_r(kb)
CF = {'Z1': [[1.0], [-1.0], [0.0], [0.0]],
      'Z2': [[1.0], [0.0], [-1.0], [0.0]],
      'Z3': [[1.0, 0.2], [-0.3, 0.9], [0.0, 0.0], [-0.7, -1.1]],
      'Y3': [[0.75, -0.5], [0.0, 0.0], [-0.25, 1.0], [-0.5, -0.5]],
      'Y4': [[0.5, 0.25], [-0.75, 0.5], [0.5, -1.0], [-0.25, 0.25]],
      'Z4': [[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [-0.6, -0.7, -0.2]]}
V = np.array(CF[cfg], float)
assert np.all(np.abs(V.sum(0)) < 1e-15)


def wi(kh, w, j, pol):
    """leg j (0-based) contracted; pol: polarizations of the box legs in the original frame (pol[j] ignored)."""
    r = np.roll(r0, -j, axis=0); khr = np.roll(kh, -j, axis=0); pr = list(pol[j:] + pol[:j])
    p = list(pr); p[0] = None
    A = R.amp(r, khr, w, pol=p, n=n)
    kA = np.tensordot(r[-1] - r[0], A, axes=(0, 0))
    kU = np.zeros_like(kA)
    for a in range(kh.shape[1]):
        if khr[0, a] != 0:
            p[0] = a
            kU = kU + khr[0, a] * R.amp(r, khr, w, pol=p, n=n)
    ptri = list(pr[1:])
    khA = np.vstack([khr[1:-1], khr[-1] + khr[0]]); rA = np.vstack([r[1:-1], r[0]])
    khB = np.vstack([khr[0] + khr[1], khr[2:]]); rB = r[1:]
    ct = -1j * (R.amp(rA, khA, w, pol=ptri, n=2 * n) - R.amp(rB, khB, w, pol=ptri, n=2 * n))
    return kA + kU - ct, kA, kU, ct


def defects(kh, w):
    """all four legs, 4D polarizations (the box A computed once and rotated by cyclicity, as F13 r2)."""
    A = R.amp(r0, kh, w, n=n)
    out = []
    for j in range(4):
        r = np.roll(r0, -j, axis=0); khr = np.roll(kh, -j, axis=0)
        Ar = np.transpose(A, list(np.roll(np.arange(4), -j)))
        kA = np.tensordot(r[-1] - r[0], Ar, axes=(0, 0))
        kU = np.zeros_like(kA)
        for a in range(kh.shape[1]):
            if khr[0, a] != 0:
                kU = kU + khr[0, a] * R.amp(r, khr, w, pol=[a, None, None, None], n=n)
        khA = np.vstack([khr[1:-1], khr[-1] + khr[0]]); rA = np.vstack([r[1:-1], r[0]])
        khB = np.vstack([khr[0] + khr[1], khr[2:]]); rB = r[1:]
        ct = -1j * (R.amp(rA, khA, w, n=2 * n) - R.amp(rB, khB, w, n=2 * n))
        out.append((kA + kU - ct, kA, kU, ct))
    return out, A


t0 = time.time()
D0, A0 = defects(np.zeros((4, 1)), 1.0)
sz = np.abs(D0[0][0]).max()
print(f'r1 {cfg}, momenta {mset}, n = {n}: khat_i = q *', V.tolist())
print('reference khat = 0: 48 pi^2 c1 per leg = '
      + ', '.join(f'{(R.fit_eps(D0[j][0], [kb[j], kb[(j+1)%4], kb[(j+2)%4]])[0][0]*48*np.pi**2).real:.8f}' for j in range(4))
      + f'  [{time.time()-t0:.0f}s]', flush=True)
if mode == 'pt':
    for a in sys.argv[5:]:
        w, q = (float(x) for x in a.split(','))
        t0 = time.time()
        D, A = defects(q * V, w)
        dev = [np.abs(D[j][0] - D0[j][0]).max() / np.abs(D0[j][0]).max() for j in range(4)]
        cs = [R.fit_eps(D[j][0], [kb[j], kb[(j+1)%4], kb[(j+2)%4]]) for j in range(4)]
        dkA = max(np.abs(D[j][1] - D0[j][1]).max() for j in range(4)) / sz
        kU = max(np.abs(D[j][2]).max() for j in range(4)) / sz
        print(f'RESULT {cfg} {mset} n={n} w={w} q={q}: dev_j = ' + ', '.join(f'{d:.2e}' for d in dev)
              + '; 48pi^2 c = ' + '; '.join(f'({(c[0]*48*np.pi**2).real:+.6f},{(c[1]*48*np.pi**2).real:+.1e},{(c[2]*48*np.pi**2).real:+.1e}) res {res:.0e}' for c, res in cs)
              + f'; |dk.A| = {dkA:.3f}, |khat.U| = {kU:.3f}, |A-A4D|/|A4D| = {np.abs(A-A0).max()/np.abs(A0).max():.3f}  [{time.time()-t0:.0f}s]', flush=True)
elif mode == 'spec':
    js, ps = sys.argv[5].split(':')
    j = int(js) - 1
    pol = [None if x == '-' else int(x) for x in ps.split(',')]
    t0 = time.time()
    D, kA, kU, ct = wi(V.copy(), 1.0, j, pol)
    print(f'RESULT {cfg} {mset} n={n} spec leg {j+1} contracted, pol {pol}: |Delta|/|Delta4D| = {np.abs(D).max()/sz:.2e}'
          f' (|k.A| {np.abs(kA).max()/sz:.3f}, |khat.U| {np.abs(kU).max()/sz:.3f}, |contact| {np.abs(ct).max()/sz:.3f})'
          f'  [{time.time()-t0:.0f}s]', flush=True)
else:
    raise SystemExit('mode?')
