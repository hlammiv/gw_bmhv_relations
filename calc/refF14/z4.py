"""z4: K-hat = 0 colour-ordered odd box with bulk legs, Ward-identity defect on every leg, own evaluator rq.py.
   Delta_j = k_j . A + khat_j . U_j - contact_j,
   contact_j = -i [A3(j+1, j+2, (j+3)+j) - A3(j+j+1, j+2, j+3)]   (propagator before / after leg j removed),
compared with the khat = 0 defect, which itself is compared with (1/48 pi^2) eps k_j.
Every leg j is computed in its own rotated frame (no use of cyclicity of a single box tensor).

Usage: python3 z4.py pt  CFG h w,q [w,q ...]     CFG: Z4 (F11/F12 four bulk legs, 3 dir) | Y4 | Z1 | G (Khat != 0 check)
       python3 z4.py ref h
Options via env: DU (default 0.2), UMIN (-18), UMAX (22), HT (triangle h, default h*0.75)."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import rq

DU = float(os.environ.get('DU', 0.2)); UMIN = float(os.environ.get('UMIN', -18)); UMAX = float(os.environ.get('UMAX', 22))
mode = sys.argv[1]; h = float(sys.argv[3] if mode in ('pt', 'spec') else sys.argv[2])
HT = float(os.environ.get('HT', 0.75 * h))
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]])   # F11 momenta (set W)
if os.environ.get('MSET') == 'M':     # F13's momenta (used with Y4)
    kb = np.array([[-0.6, 0.25, 0.4, 0.15], [0.2, -0.7, 0.1, 0.45], [0.35, 0.3, -0.5, -0.2]])
kb = np.vstack([kb, -kb.sum(0)])
r0 = rq.legs_r(kb)
CF = {'Z4': [[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [-0.6, -0.7, -0.2]],
      'Z1': [[1.0], [-1.0], [0.0], [0.0]],
      'Y4': [[0.5, 0.25], [-0.75, 0.5], [0.5, -1.0], [-0.25, 0.25]],
      'G': [[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [0.2, 0.3, 0.3]]}   # generic, Khat != 0


def A_(r, kh, w, pol=None, hh=None):
    return rq.amp(r, kh, w, pol=pol, h=hh or h, umin=UMIN, umax=UMAX, du=DU)


def leg_wi(kh, w, j):
    r = np.roll(r0, -j, axis=0); khr = np.roll(kh, -j, axis=0)
    A = A_(r, khr, w)
    kA = np.tensordot(r[-1] - r[0], A, axes=(0, 0))
    kU = np.zeros_like(kA)
    for a in range(kh.shape[1]):
        if khr[0, a] != 0:
            kU = kU + khr[0, a] * A_(r, khr, w, pol=[a, None, None, None])
    rA = np.vstack([r[1:3], r[0]]); khA = np.vstack([khr[1:3], khr[3] + khr[0]])
    rB = r[1:]; khB = np.vstack([khr[0] + khr[1], khr[2:]])
    ct = -1j * (A_(rA, khA, w, hh=HT) - A_(rB, khB, w, hh=HT))
    return kA + kU - ct, kA, kU, ct, A


def spec_wi(kh, w, j, pol):
    """leg j (0-based) contracted, pol = transverse polarizations of the other legs in the original frame."""
    r = np.roll(r0, -j, axis=0); khr = np.roll(kh, -j, axis=0); pr = list(pol[j:] + pol[:j]); pr[0] = None
    A = A_(r, khr, w, pol=pr)
    kA = np.tensordot(r[-1] - r[0], A, axes=(0, 0))
    kU = np.zeros_like(kA)
    for a in range(kh.shape[1]):
        if khr[0, a] != 0:
            p = list(pr); p[0] = a
            kU = kU + khr[0, a] * A_(r, khr, w, pol=p)
    pt = pr[1:]
    rA = np.vstack([r[1:3], r[0]]); khA = np.vstack([khr[1:3], khr[3] + khr[0]])
    rB = r[1:]; khB = np.vstack([khr[0] + khr[1], khr[2:]])
    ct = -1j * (A_(rA, khA, w, pol=pt, hh=HT) - A_(rB, khB, w, pol=pt, hh=HT))
    return kA + kU - ct, kA, kU, ct


def all_legs(kh, w):
    return [leg_wi(kh, w, j) for j in range(4)]


t0 = time.time()
D0 = all_legs(np.zeros((4, 1)), 1.0)
sz = np.abs(D0[0][0]).max()
c1 = [rq.fit_eps(D0[j][0], [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]]) for j in range(4)]
print(f'z4 h={h} hT={HT} du={DU} u=[{UMIN},{UMAX}]  reference khat=0: 48pi^2 (c1,c2,c3) per leg = '
      + '; '.join(f'({(c[0]*48*np.pi**2).real:+.8f},{abs(c[1]*48*np.pi**2):.1e},{abs(c[2]*48*np.pi**2):.1e}) res {res:.0e}' for c, res in c1)
      + f'  [{time.time()-t0:.0f}s]', flush=True)
if mode == 'spec':
    cfg = sys.argv[2]; V = np.array(CF[cfg], float)
    for case in sys.argv[4:]:
        js, ps = case.split(':'); j = int(js) - 1
        pol = [None if x == '-' else int(x) for x in ps.split(',')]
        t0 = time.time()
        D, kA, kU, ct = spec_wi(V.copy(), 1.0, j, pol)
        print(f'RESULT {cfg} h={h} spec leg {j+1} contracted, pol {pol}: |Delta|/|Delta4D| = {np.abs(D).max()/sz:.2e} '
              f'(|k.A| {np.abs(kA).max()/sz:.3f}, |khat.U| {np.abs(kU).max()/sz:.3f}, |contact| {np.abs(ct).max()/sz:.3f})  [{time.time()-t0:.0f}s]', flush=True)
if mode == 'pt':
    cfg = sys.argv[2]
    V = np.array(CF[cfg], float)
    for a in sys.argv[4:]:
        w, q = (float(x) for x in a.split(','))
        t0 = time.time()
        kh = q * V
        D = all_legs(kh, w)
        if cfg == 'G':
            dev = [np.abs(D[j][0]).max() / sz for j in range(4)]
            print(f'RESULT G h={h} w={w} q={q}: Khat != 0 exact WI, |Delta_j|/|Delta4D| = ' + ', '.join(f'{x:.1e}' for x in dev)
                  + f'; |k.A| = {max(np.abs(D[j][1]).max() for j in range(4))/sz:.3f}, |khat.U| = {max(np.abs(D[j][2]).max() for j in range(4))/sz:.3f}  [{time.time()-t0:.0f}s]', flush=True)
            continue
        dev = [np.abs(D[j][0] - D0[j][0]).max() / np.abs(D0[j][0]).max() for j in range(4)]
        cs = [rq.fit_eps(D[j][0], [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]]) for j in range(4)]
        dkA = max(np.abs(D[j][1] - D0[j][1]).max() for j in range(4)) / sz
        kU = max(np.abs(D[j][2]).max() for j in range(4)) / sz
        A, A0 = D[0][4], D0[0][4]
        # cyclicity cross-check of the separately computed rotated boxes
        cyc = max(np.abs(np.transpose(D[0][4], list(np.roll(np.arange(4), -j))) - D[j][4]).max() for j in range(4)) / np.abs(A).max()
        print(f'RESULT {cfg} h={h} w={w} q={q}: dev_j = ' + ', '.join(f'{x:.2e}' for x in dev)
              + '; 48pi^2 c = ' + '; '.join(f'({(c[0]*48*np.pi**2).real:+.6f},{(c[1]*48*np.pi**2).real:+.1e},{(c[2]*48*np.pi**2).real:+.1e})' for c, _ in cs)
              + f'; |dk.A| = {dkA:.3f}, |khat.U| = {kU:.3f}, |A-A4D|/|A4D| = {np.abs(A-A0).max()/np.abs(A0).max():.3f}; cyclicity {cyc:.0e}  [{time.time()-t0:.0f}s]', flush=True)
