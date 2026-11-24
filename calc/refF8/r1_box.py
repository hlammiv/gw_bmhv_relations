"""refF8 / r1: referee's own odd triangle and odd box (rf8_common.Amp), two NEW 4D momentum sets.
 (1) N = 3: 4D proper-time triangle Bose symmetric, |C| = 1/12 pi^2, phase; one bulk leg F(lambda=0.5) = 0.7186193 (F4)
 (2) C4 (the l^4 term of the box, 4D log coefficient) = 0 per ordering
 (3) 4D box (Khat = 0) quadrature convergence; C-parity: reversed orientation = -A (4D and at finite khat)
 (4) colour-ordered Ward identity at Khat != 0 on a 4D leg (khat_1 = 0):
       k1.A(1234) = -i[A3(2,3,4+1) - A3(1+2,3,4)]      (tests the quartet sign and all pair terms)
Usage: python3 r1_box.py [box order]
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rf8_common import Amp, EPS

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

OB = int(sys.argv[1]) if len(sys.argv) > 1 else 8
rng = np.random.default_rng(2026)
# new momentum sets (not the worker's): set P and set R
kP = np.array([[0.42, -0.13, 0.27, -0.35], [-0.21, 0.48, 0.05, 0.17], [0.11, -0.29, -0.44, 0.23]]); kP = np.vstack([kP, -kP.sum(0)])
kR = np.array([[-0.37, 0.22, 0.31, 0.08], [0.15, -0.41, 0.26, -0.33], [0.29, 0.18, -0.12, 0.45]]); kR = np.vstack([kR, -kR.sum(0)])
sets = {'P': kP, 'R': kR}

tri = Amp(3, 24)
C0 = 1j / (12 * np.pi**2)

def legdiv3(G, k):
    out = []
    for leg in range(3):
        M = np.tensordot(k[leg], G, axes=([0], [leg]))
        o = [k[j] for j in range(3) if j != leg]
        E = np.einsum('xyab,a,b->xy', EPS, o[0], o[1])
        c = np.sum(M * E) / np.sum(E * E)
        out.append((c, np.linalg.norm(M - c * E) / np.linalg.norm(c * E)))
    return out

for lab, k4 in sets.items():
    k = np.array([k4[0] + k4[3], k4[1], k4[2]])          # a triangle from the set
    Ga = tri(k)
    Gb = np.transpose(tri(k[[0, 2, 1]]), (0, 2, 1))
    G = Ga + Gb
    ld = legdiv3(G, k)
    c = np.array([x[0] for x in ld]); r = max(x[1] for x in ld)
    check(f'(1)[{lab}] 4D PT triangle: leg divergences equal, C/(i/12pi^2) = 1, local residual small',
          np.allclose(c / C0, 1, atol=2e-7) and r < 1e-7, f'C/(i/12pi^2) = {np.round(c / C0, 8)}, resid {r:.1e}')
    check(f'(1)[{lab}] two orientations have equal odd parts', np.abs(Ga - Gb).max() < 1e-8 * np.abs(Ga).max(),
          f'{np.abs(Ga - Gb).max() / np.abs(Ga).max():.1e}')
# sum W L2 = 0 (cutoff independence of the triangle)
from rf8_common import numerators
Dl, sl3 = tri.kin(k)
L2 = np.einsum('n,n...->...', tri.W, numerators(3, sl3)['L2'])
check('(1) triangle: sum_nodes W L2 = 0 (no log-cutoff dependence)', np.abs(L2).max() < 1e-12, f'{np.abs(L2).max():.1e}')
# F4 one-bulk-leg number, momentum set A of the F4/F5 referee
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); kA = np.array([-k2 - k3, k2, k3])
GA = tri(kA) + np.transpose(tri(kA[[0, 2, 1]]), (0, 2, 1))
kh1 = np.array([[1.0], [0.0], [0.0]])
G1 = tri(kA, kh1) + np.transpose(tri(kA[[0, 2, 1]], kh1[[0, 2, 1]]), (0, 2, 1))
CA = legdiv3(GA, kA)[0][0]
F = legdiv3(G1, kA)[0][0] / (3 * CA)
check('(1) one bulk leg lambda = 0.5: F = 0.7186193 (F4, refF6)', abs(F - 0.7186193) < 5e-7, f'F = {F.real:.8f}')

# (2) C4
from rf8_common import numerators as _num
L4 = _num(4, np.zeros((1, 4, 4)))['L4'][0]
check('(2) C4 = l^4 coefficient of the odd box (per ordering) vanishes identically', np.abs(L4).max() < 1e-12, f'max {np.abs(L4).max():.1e}')

# (3) 4D box
box = {o: Amp(4, o) for o in (OB - 2, OB)}
A4 = {}
for lab, k4 in sets.items():
    t0 = time.time()
    a1 = box[OB - 2](k4); a2 = box[OB](k4)
    A4[lab] = a2
    check(f'(3)[{lab}] 4D box converged (order {OB-2} vs {OB})', np.abs(a1 - a2).max() < 3e-5 * np.abs(a2).max(),
          f'{np.abs(a1 - a2).max() / np.abs(a2).max():.1e}, |A| = {np.abs(a2).max():.4e} ({time.time()-t0:.0f}s)')
    rev = box[OB](k4[[3, 2, 1, 0]])          # reversed orientation: legs 4,3,2,1
    rev = np.transpose(rev, (3, 2, 1, 0))
    check(f'(3)[{lab}] 4D box C-odd: reversed orientation = -A', np.abs(rev + a2).max() < 1e-6 * np.abs(a2).max(),
          f'|A+Arev|/|A| = {np.abs(rev + a2).max() / np.abs(a2).max():.1e}')
np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'r1_A4D.npy'), np.array([A4['P'], A4['R']]))

# (3') C-odd at finite khat
k4 = kP
khb = np.array([[0.3, -0.2, 0.1], [0.05, 0.4, -0.3], [-0.25, 0.1, 0.35], [0.2, 0.3, 0.15]])
t0 = time.time()
a = box[OB - 2](k4, khb)
rev = np.transpose(box[OB - 2](k4[[3, 2, 1, 0]], khb[[3, 2, 1, 0]]), (3, 2, 1, 0))
check('(3) box at finite khat (3 directions) C-odd', np.abs(rev + a).max() < 1e-10 * np.abs(a).max(),
      f'{np.abs(rev + a).max() / np.abs(a).max():.1e} ({time.time()-t0:.0f}s)')

# (4) Ward identity on a 4D leg
tri_hi = Amp(3, 28)
def WI(k4, kh, Abox):
    lhs = np.tensordot(k4[0], Abox, axes=([0], [0]))
    ka = np.array([k4[1], k4[2], k4[3] + k4[0]]); kha = np.array([kh[1], kh[2], kh[3] + kh[0]])
    kb = np.array([k4[0] + k4[1], k4[2], k4[3]]); khb_ = np.array([kh[0] + kh[1], kh[2], kh[3]])
    rhs = -1j * (tri_hi(ka, kha) - tri_hi(kb, khb_))
    return np.abs(lhs - rhs).max() / np.abs(lhs).max(), np.abs(lhs).max()

for label, kh in (('legs 2,3,4 bulk, 3 directions', np.array([[0, 0, 0], [0.35, -0.15, 0.2], [-0.1, 0.45, -0.25], [0.3, 0.1, 0.4]])),
                  ('only leg 3 bulk', np.array([[0.0], [0.0], [0.9], [0.0]])),
                  ('legs 2,4 bulk, 2 directions, near-cancelling', np.array([[0, 0], [0.5, 0.3], [0, 0], [-0.45, -0.32]]))):
    devs = []
    for o in (OB - 2, OB):
        t0 = time.time()
        d, nl = WI(kP, kh, box[o](kP, kh))
        devs.append(d)
    check(f'(4) colour-ordered WI on the 4D leg 1 at Khat != 0, {label}', devs[-1] < 2e-5,
          f'rel dev {devs[0]:.1e} (order {OB-2}) -> {devs[1]:.1e} (order {OB}); |k1.A| = {nl:.3e} ({time.time()-t0:.0f}s)')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
