"""u2: the Khat = 0 odd triangle with bulk legs carrying khat_i != 0 (sum khat_i = 0) and species-dependent omega
(item (b) of J1; F4 Sec. 5 item 4 was [C]).

At Khat = 0 the transverse weight does not regulate (m0 -> 1 as T -> 0), so the triangle is defined, as at khat = 0,
by the proper-time order (x before T; the pointwise 1/T term has coefficient int d^2x C2 = 0).  Computed here:
    D_j = k_j . Gamma + khat_j . U_j        (full bulk Ward-identity operator on leg j; contact terms are odd
                                             two-point functions, which vanish identically)
for (i) two bulk legs khat, -khat and one 4D leg, (ii) three bulk legs, sum khat = 0 (planar), at several omega and
|khat|.  Claim tested:  D_j = C eps k k  on every leg with C = i/(12 pi^2), INDEPENDENT of omega and khat, while
Gamma itself and the separate pieces k.Gamma, khat.U depend on both.  Hence for species-dependent omega_i the
Ward-identity defect of sum_i Y_i^3 Gamma(omega_i) is  (sum_i Y_i^3) C eps k k  exactly: it vanishes for
anomaly-free charges although the amplitude sum does not.
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from tf10_common import amp, box_r, EPS

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

C = 1j / (12 * np.pi**2)
ORDER = 22
QUICK = bool(os.environ.get('F10_QUICK'))
if QUICK:
    import tf10_common as tc; ORDER = 6; tc.TSUB = 8
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
K = [k1, k2, k3]


def epskk(a, b):
    return np.einsum('xyab,a,b->xy', EPS, a, b)

def coef(M, a, b):
    E = epskk(a, b); c = np.sum(M * E) / np.sum(E * E)
    return c, np.linalg.norm(M - c * E) / (abs(c) * np.linalg.norm(E) + 1e-300)


def triangle(kh, w, ks=K, want_U=True):
    """sum of both orientations.  Returns Gamma (mu1 mu2 mu3), and for each leg j the tensors kG_j = k_j.Gamma and
    kU_j = khat_j.U_j (indices: remaining legs, ascending)."""
    kh = np.asarray(kh, float)
    ka, kb_, kc = ks
    ra = box_r([ka, kb_, kc]); rb = box_r([ka, kc, kb_]); khb = kh[[0, 2, 1]]
    Ga = amp(ra, kh, w, order=ORDER)
    Gb = np.transpose(amp(rb, khb, w, order=ORDER), (0, 2, 1))
    G = Ga + Gb
    kG = [np.einsum('m,mxy->xy', ka, G), np.einsum('x,mxy->my', kb_, G), np.einsum('y,mxy->mx', kc, G)]
    kU = []
    if want_U:
        posb = {1: 0, 2: 2, 3: 1}                      # position of leg j in orientation b = (1, 3, 2)
        for j in (1, 2, 3):
            tot = np.zeros((4, 4), complex)
            for a in range(kh.shape[1]):
                if kh[j - 1, a] == 0:
                    continue
                pa = [None] * 3; pa[j - 1] = a
                Ua = amp(ra, kh, w, pol=pa, order=ORDER)
                pb = [None] * 3; pb[posb[j]] = a
                Ub = amp(rb, khb, w, pol=pb, order=ORDER)
                if j == 1:
                    Ub = Ub.T                           # remaining legs (3, 2) -> (2, 3)
                tot += kh[j - 1, a] * (Ua + Ub)
            kU.append(tot)
    return G, kG, kU


def legc(Ds, ks=K):
    ka, kb_, kc = ks
    c1, r1 = coef(Ds[0], kb_, kc); c2, r2 = coef(Ds[1].T, kc, ka); c3, r3 = coef(Ds[2], ka, kb_)
    return np.array([c1, c2, c3]) / C, max(r1, r2, r3)

# ---------------------------------------------------------------- reference: khat = 0
t0 = time.time()
G0, kG0, _ = triangle(np.zeros((3, 1)), 1.0, want_U=False)
c0, res0 = legc(kG0)
check('(0) khat = 0: Bose-symmetric proper-time triangle, (1, 1, 1) C', np.abs(c0 - 1).max() < 1e-7 and res0 < 1e-7,
      f'c/C = {np.round(c0.real, 9)}, non-eps residual {res0:.1e}  [{time.time()-t0:.0f}s]')

# ---------------------------------------------------------------- (i), (ii): Khat = 0 with khat != 0
configs = [('two bulk legs (1,2): khat, -khat; leg 3 4D', lambda q: np.array([[q, 0.0], [-q, 0.0], [0.0, 0.0]])),
           ('two bulk legs (2,3)', lambda q: np.array([[0.0, 0.0], [0.6 * q, 0.8 * q], [-0.6 * q, -0.8 * q]])),
           ('three bulk legs, planar, sum = 0', lambda q: q * np.array([[1.0, 0.2], [-0.3, 0.9], [-0.7, -1.1]]))]
store = {}
print('\n  D_j/(C eps k k) on legs (1,2,3);   k.Gamma alone;   |Gamma - Gamma(khat=0)|/|Gamma(khat=0)|')
for name, mk in configs:
    worst = 0; worst_res = 0
    for w in ((1.0,) if QUICK else (0.5, 1.0, 2.0)):
        for q in ((1.0,) if QUICK else (0.4, 1.0, 2.0)):
            kh = mk(q)
            t0 = time.time()
            G, kG, kU = triangle(kh, w)
            cD, resD = legc([kG[j] + kU[j] for j in range(3)])
            cG, _ = legc(kG)
            dG = np.abs(G - G0).max() / np.abs(G0).max()
            store[(name, w, q)] = (G, cD)
            worst = max(worst, np.abs(cD - 1).max()); worst_res = max(worst_res, resD)
            print(f'  {name[:22]:22s} w = {w:3.1f} q = {q:3.1f}:  D/C = ({cD[0].real:+.7f}, {cD[1].real:+.7f}, {cD[2].real:+.7f}) '
                  f'[im {np.abs(cD.imag).max():.0e}, res {resD:.0e}];  k.Gamma/C = ({cG[0].real:+.4f}, {cG[1].real:+.4f}, {cG[2].real:+.4f});'
                  f'  dGamma = {dG:.3f}  [{time.time()-t0:.0f}s]', flush=True)
    check(f'(b) {name}: D_j = C eps k k on all three legs for all omega, khat', worst < 2e-6 and worst_res < 2e-6,
          f'max |D/C - 1| = {worst:.1e}, max non-eps residual {worst_res:.1e}')

# ---------------------------------------------------------------- rotation / reflection control (referee F12)
# The planar set is O(2)-invariant physics: k.Gamma and Gamma must not change under a rotation or reflection of the
# khat's.  Before the Khat snapping in tf10_common (KSNAP) the unrotated and rotated sets differed by up to 4e-3 in
# k.Gamma/C (rounding residue of Khat amplified at T -> 0), while D_j was unaffected.  Shown here with KSNAP = 0 too.
import tf10_common as tc
th = 0.7; Rm = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
base = configs[2][1](1.0)
rot = base @ Rm.T
refl = base * np.array([1.0, -1.0])
G_ref, cD_ref = store[(configs[2][0], 1.0, 1.0)]
_, kG_ref, _ = triangle(base, 1.0, want_U=False); cG_ref, _ = legc(kG_ref)
print(f'\n  rotation control, planar, w = q = 1 (snapped): k.Gamma/C = ({cG_ref[0].real:.6f}, {cG_ref[1].real:.6f}, '
      f'{cG_ref[2].real:.6f})')
worst_rot = 0
for nm, kh in (('rotated 0.7 rad', rot), ('reflected', refl)):
    G, kG, kU = triangle(kh, 1.0)
    cG, _ = legc(kG); cD, _ = legc([kG[j] + kU[j] for j in range(3)])
    dev = max(np.abs(cG - cG_ref).max(), np.abs(G - G_ref).max() / np.abs(G_ref).max() if nm != 'reflected' else 0)
    worst_rot = max(worst_rot, np.abs(cG - cG_ref).max())
    print(f'     {nm:16s} Khat = {kh.sum(0)}: k.Gamma/C = ({cG[0].real:.6f}, {cG[1].real:.6f}, {cG[2].real:.6f}),'
          f'  D/C - 1 = {np.abs(cD - 1).max():.1e},  |d k.Gamma/C| = {np.abs(cG - cG_ref).max():.1e}', flush=True)
check('(b) planar Khat = 0: k.Gamma invariant under rotation and reflection of the khat (snapped Khat)', worst_rot < 1e-7,
      f'max deviation {worst_rot:.1e}')
tc.KSNAP = 0.0
for nm, kh in (('unrotated', base), ('rotated 0.7 rad', rot)):
    _, kG, _ = triangle(kh, 1.0, want_U=False); cG, _ = legc(kG)
    print(f'     KSNAP = 0, {nm:16s}: k.Gamma/C = ({cG[0].real:.6f}, {cG[1].real:.6f}, {cG[2].real:.6f})  '
          f'(unstable, for the record)', flush=True)
tc.KSNAP = 1e-12

# ---------------------------------------------------------------- species sum with unequal omega
species = [('Q', 6, -1 / 6, 0.7), ('u', 3, 2 / 3, 1.3), ('d', 3, -1 / 3, 0.9), ('L', 2, 1 / 2, 1.6), ('e', 1, -1.0, 0.5)]
sY3 = sum(m * Y**3 for _, m, Y, _ in species)
kh = configs[0][1](1.0)
Gs = 0; Ds = [0, 0, 0]; scale = 0
for _, m, Y, w in species:
    G, kG, kU = triangle(kh, w)
    Gs = Gs + m * Y**3 * G; scale += abs(m * Y**3) * np.abs(G).max()
    for j in range(3):
        Ds[j] = Ds[j] + m * Y**3 * (kG[j] + kU[j])
dmax = max(np.abs(d).max() for d in Ds)
ref = abs(C) * np.abs(epskk(k2, k3)).max()
print(f'\n  one SM generation, omega_i = 0.5..1.6, sum Y^3 = {sY3:.1e}; two bulk legs khat = (1, -1):')
print(f'     |sum_i Y_i^3 Gamma_i| / sum_i |Y_i^3 Gamma_i| = {np.abs(Gs).max()/scale:.4e}   (amplitude sum does not vanish)')
print(f'     max |sum_i Y_i^3 D_j,i| / |C eps k k|          = {dmax/ref:.2e}        (its Ward-identity defect does)')
check('(b) anomaly-free species sum with unequal omega_i: amplitude nonzero, defect zero',
      np.abs(Gs).max() / scale > 1e-4 and dmax / ref < 5e-6)

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
