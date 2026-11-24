"""r2: the Khat = 0 colour-ordered odd box with bulk legs (sum khat_i = 0 exactly): Ward-identity defect on every leg
   Delta_j = k_j . A + khat_j . U_j - contact_j,  contact_j = -i[A3(j+1, j+2, j+3 (+) j) - A3(j (+) j+1, j+2, j+3)],
compared with the khat = 0 (4D proper-time) defect (1/48 pi^2) eps k_j.  Referee code (rf13), proper-time order.
Usage: python3 r2_khat0.py CONFIG n mset [w,q ...]   CONFIG: Z1 | Z2 | Y3 (three bulk legs, 2 directions, referee's)"""
import sys, time
import numpy as np
sys.path.insert(0, '.')
import rf13 as R
cfg = sys.argv[1]; n = int(sys.argv[2]); mset = sys.argv[3]
pts = [tuple(float(v) for v in a.split(',')) for a in sys.argv[4:]] or [(1.0, 1.0)]
if mset == 'W':
    kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]])
else:
    kb = np.array([[-0.6, 0.25, 0.4, 0.15], [0.2, -0.7, 0.1, 0.45], [0.35, 0.3, -0.5, -0.2]])
kb = np.vstack([kb, -kb.sum(0)])
r0 = R.legs_r(kb)


def khcfg(q):
    if cfg == 'Z1':
        return np.array([[q], [-q], [0.0], [0.0]])
    if cfg == 'Z2':
        return np.array([[q], [0.0], [-q], [0.0]])
    if cfg == 'Y3':     # legs 1, 3, 4 bulk, two directions, exact zero sum
        return q * np.array([[0.75, -0.5], [0.0, 0.0], [-0.25, 1.0], [-0.5, -0.5]])
    if cfg == 'Y4':     # four bulk legs, two directions
        return q * np.array([[0.5, 0.25], [-0.75, 0.5], [0.5, -1.0], [-0.25, 0.25]])
    raise SystemExit('config?')


def defects(kh, w):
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
print(f'reference khat = 0, n = {n}, momenta {mset}: 48 pi^2 c1 per leg = '
      + ', '.join(f'{(R.fit_eps(D0[j][0], [kb[j], kb[(j+1)%4], kb[(j+2)%4]])[0][0]*48*np.pi**2).real:.8f}' for j in range(4))
      + f'  [{time.time()-t0:.0f}s]', flush=True)
for (w, q) in pts:
    t0 = time.time()
    kh = khcfg(q)
    assert np.all(kh.sum(0) == 0)
    D, A = defects(kh, w)
    sz = np.abs(D0[0][0]).max()
    dev = [np.abs(D[j][0] - D0[j][0]).max() / np.abs(D0[j][0]).max() for j in range(4)]
    cs = [R.fit_eps(D[j][0], [kb[j], kb[(j+1)%4], kb[(j+2)%4]]) for j in range(4)]
    dkA = max(np.abs(D[j][1] - D0[j][1]).max() for j in range(4)) / sz
    kU = max(np.abs(D[j][2]).max() for j in range(4)) / sz
    print(f'{cfg} w = {w}, q = {q}: dev_j = ' + ', '.join(f'{d:.1e}' for d in dev)
          + '; 48pi^2 c = ' + '; '.join(f'({(c[0]*48*np.pi**2).real:+.6f},{(c[1]*48*np.pi**2).real:+.1e},{(c[2]*48*np.pi**2).real:+.1e}) res {res:.0e}' for c, res in cs)
          + f'; |dk.A| = {dkA:.3f}, |khat.U| = {kU:.3f}, |A-A4D|/|A4D| = {np.abs(A-A0).max()/np.abs(A0).max():.3f}  [{time.time()-t0:.0f}s]', flush=True)
