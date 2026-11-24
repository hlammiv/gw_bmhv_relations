"""refF8 / r3: box theorem on referee-chosen rays, two NEW 4D momentum sets, n up to 4, omega != 1.
  claim: lim_{s->0} A(khat = s v) = A_4D + L_box(w),  L_box = (w2 + w4 - w1 - w3)/(16 pi^2) eps^{mu1 mu2 mu3 mu4},
         w_i = v_i.V/V^2, corrections O(s^2 ln s).
  measured: dev(s) = |A - A_4D - L_box|/|A_4D|; the eps-coefficient of A - A_4D (projection on the constant eps tensor)
  vs the prediction; the non-eps remainder.
Usage: python3 r3_raylimits.py [box order]
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rf8_common import Amp, EPS, wmap

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

OB = int(sys.argv[1]) if len(sys.argv) > 1 else 8
box = Amp(4, OB)
kP = np.array([[0.42, -0.13, 0.27, -0.35], [-0.21, 0.48, 0.05, 0.17], [0.11, -0.29, -0.44, 0.23]]); kP = np.vstack([kP, -kP.sum(0)])
kR = np.array([[-0.37, 0.22, 0.31, 0.08], [0.15, -0.41, 0.26, -0.33], [0.29, 0.18, -0.12, 0.45]]); kR = np.vstack([kR, -kR.sum(0)])

def Lbox(w):
    return (w[1] + w[3] - w[0] - w[2]) / (16 * np.pi**2) * EPS

def epsc(M):
    return np.sum(M * EPS) / 24.0

rays = {
    'n=2 random': np.array([[0.7, -0.2], [0.1, 0.6], [-0.3, 0.4], [0.5, 0.1]]),
    'n=4 random': np.array([[0.2, -0.5, 0.3, 0.1], [0.6, 0.1, -0.2, 0.4], [-0.1, 0.3, 0.5, -0.3], [0.3, 0.2, 0.1, 0.6]]),
    'leg 2 only': np.array([[0.0], [1.0], [0.0], [0.0]]),
    'legs 1,3 only': np.array([[0.6, 0.2], [0, 0], [0.3, -0.5], [0, 0]]),
    'collinear, signs': np.array([[1.0], [-0.7], [0.4], [0.5]]),
    'near-cancel V': np.array([[0.9, 0.1], [-0.4, 0.75], [-0.45, -0.8], [-0.02, -0.03]]),
}
A4D = {'P': box(kP), 'R': box(kR)}
for lab in A4D:
    print(f'   A_4D[{lab}] max |A| = {np.abs(A4D[lab]).max():.5e}, eps-coef {epsc(A4D[lab]):.3e}')

for lab, k4 in (('P', kP), ('R', kR)):
    for nm, v in rays.items():
        if lab == 'R' and nm in ('n=4 random', 'legs 1,3 only'):
            continue
        w = wmap(v)
        devs = []
        t0 = time.time()
        svals = (1e-2, 3e-3, 1e-3)
        for s in svals:
            A = box(k4, s * v)
            D = A - A4D[lab]
            devs.append(np.abs(D - Lbox(w)).max() / np.abs(A4D[lab]).max())
        ce = epsc(D); cp = epsc(Lbox(w))
        r1, r2 = devs[0] / devs[1], devs[1] / devs[2]
        print(f'   [{lab}] {nm:17s} w = {np.round(w, 4)}: eps-coef meas {ce.real:.7e} pred {cp:.7e}; dev {devs[0]:.1e}, {devs[1]:.1e}, {devs[2]:.1e}'
              f'; ratios {r1:.1f} (s^2 11.1, s^2 ln s 9.0), {r2:.1f} (9.0, 7.4) ({time.time()-t0:.0f}s)', flush=True)
        check(f'(1)[{lab}] ray {nm}: lim A = A_4D + L_box(w)', devs[-1] < 3e-5 * max(1, np.abs(w).max()),
              f'eps-coef ratio {ce.real / cp if cp != 0 else ce.real:.6f}')

# omega
v = rays['n=2 random']; w = wmap(v)
for om in (0.5, 2.0):
    A = box(kP, 1e-3 * v, om=om)
    d = np.abs(A - A4D['P'] - Lbox(w)).max() / np.abs(A4D['P']).max()
    check(f'(2) omega = {om}: same limit', d < 5e-5, f'dev {d:.1e}')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
