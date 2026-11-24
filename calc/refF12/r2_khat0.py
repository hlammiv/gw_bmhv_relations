"""r2: Khat = 0 odd triangle with bulk legs (sum khat = 0), species-dependent omega; independent code (rc.py).
Proper-time order (x before T; the e^{-T} subtraction of the pointwise 1/T term, whose x-integral is zero, is the
prescription).  Tests D_j = k_j.Gamma + khat_j.U_j against the 4D (khat = 0) value computed with the same rule.
Usage: python3 r2_khat0.py n"""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import rc

n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
UMIN = float(sys.argv[2]) if len(sys.argv) > 2 else -16.0
C = 1j / (12 * np.pi**2)
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
K = [k1, k2, k3]


def triangle(kh, w, want_U=True, UMIN=UMIN):
    kh = np.asarray(kh, float)
    if kh.ndim == 1:
        kh = kh[:, None]
    ra = rc.legs_r(K); rb = rc.legs_r([k1, k3, k2]); khb = kh[[0, 2, 1]]
    G = rc.amp(ra, kh, w, n=n, umin=UMIN) + np.transpose(rc.amp(rb, khb, w, n=n, umin=UMIN), (0, 2, 1))
    kG = [np.einsum('m,mxy->xy', k1, G), np.einsum('x,mxy->my', k2, G), np.einsum('y,mxy->mx', k3, G)]
    kU = [np.zeros((4, 4), complex) for _ in range(3)]
    if want_U:
        slot_b = {0: 0, 1: 2, 2: 1}                 # leg j sits in slot slot_b[j] of orientation (1,3,2)
        for j in range(3):
            for a in range(kh.shape[1]):
                if kh[j, a] == 0:
                    continue
                pa = [None] * 3; pa[j] = a
                pb = [None] * 3; pb[slot_b[j]] = a
                Ua = rc.amp(ra, kh, w, pol=pa, n=n, umin=UMIN)
                Ub = rc.amp(rb, khb, w, pol=pb, n=n, umin=UMIN)
                if j == 0:
                    Ub = Ub.T
                kU[j] += kh[j, a] * (Ua + Ub)
    return G, kG, kU


def legc(Ds):
    c1, r1 = rc.coef(Ds[0], k2, k3); c2, r2 = rc.coef(Ds[1].T, k3, k1); c3, r3 = rc.coef(Ds[2], k1, k2)
    return np.array([c1, c2, c3]) / C, max(r1, r2, r3)


t0 = time.time()
G0, kG0, _ = triangle(np.zeros((3, 1)), 1.0, want_U=False)
REF = {UMIN: (G0, kG0)}
for um in (-12.0,):
    REF[um] = triangle(np.zeros((3, 1)), 1.0, want_U=False, UMIN=um)[:2]
c0, res0 = legc(kG0)
print(f'n = {n}, umin = {UMIN}')
print(f'(0) khat = 0, Bose sum: D_j/C = {np.round(c0.real, 9)}, |C| = 1/12pi^2 check: max|c/C - 1| = {np.abs(c0 - 1).max():.1e}'
      f'  non-eps residual {res0:.1e} [{time.time() - t0:.0f}s]', flush=True)
# d = 2 at Khat = 0: the JW/Mehler split loses ~eps/T^2 per empty-or-cancelling direction at small T (fw/t_dir2.py),
# so the d = 2 configurations use umin = -12 and are compared with the 4D reference at the SAME umin (the missing
# T < e^-12 slice is the 4D one up to O(T khat^2)).  (0,qh,-qh) is a rotation of a one-direction configuration.
configs = [('(q,-q,0) 1 dir', lambda q: np.array([[q], [-q], [0.0]]), UMIN),
           ('(0,q,-q) 1 dir', lambda q: np.array([[0.0], [q], [-q]]), UMIN),
           ('3 planar 2 dir', lambda q: q * np.array([[1.0, 0.2], [-0.3, 0.9], [-0.7, -1.1]]), -12.0)]
for name, mk, um in configs:
    G0, kG0 = REF[um]
    worst = 0
    for w in (0.5, 1.0, 2.0):
        for q in (0.4, 1.0, 2.0):
            if name.startswith('3') and not (q == 1.0 or w == 1.0):
                continue
            t0 = time.time()
            kh = mk(q); kh = kh - kh.mean(0) * 0      # exact sums as constructed
            G, kG, kU = triangle(kh, w, UMIN=um)
            Ds = [kG[j] + kU[j] for j in range(3)]
            cD, resD = legc(Ds)
            cG, _ = legc(kG)
            rel0 = max(np.abs(Ds[j] - kG0[j]).max() / np.abs(kG0[j]).max() for j in range(3))
            worst = max(worst, rel0)
            dG = np.abs(G - G0).max() / np.abs(G0).max()
            print(f'  {name:16s} w={w:3.1f} q={q:3.1f}: D/C = ({cD[0].real:+.8f},{cD[1].real:+.8f},{cD[2].real:+.8f}) '
                  f'|D - D(khat=0)|/|D(0)| = {rel0:.1e}  res {resD:.0e}; k.G/C = ({cG[0].real:+.4f},{cG[1].real:+.4f},{cG[2].real:+.4f})'
                  f' dGamma = {dG:.3f} [{time.time() - t0:.0f}s]', flush=True)
    print(f'  => {name}: max |D_j - D_j(khat=0)|/|D_j(0)| = {worst:.1e}', flush=True)

species = [('Q', 6, -1 / 6, 0.7), ('u', 3, 2 / 3, 1.3), ('d', 3, -1 / 3, 0.9), ('L', 2, 1 / 2, 1.6), ('e', 1, -1.0, 0.5)]
kh = np.array([[1.0], [-1.0], [0.0]])
Gs = 0; Ds = [0, 0, 0]; scale = 0
G0, kG0 = REF[UMIN]
for _, m, Y, w in species:
    G, kG, kU = triangle(kh, w)
    Gs = Gs + m * Y**3 * G; scale += abs(m * Y**3) * np.abs(G).max()
    for j in range(3):
        Ds[j] = Ds[j] + m * Y**3 * (kG[j] + kU[j])
print(f'species: |sum Y^3 Gamma|/sum|Y^3 Gamma| = {np.abs(Gs).max() / scale:.4e};  '
      f'max_j |sum Y^3 D_j|/|C eps k k| = {max(np.abs(d).max() for d in Ds) / (abs(C) * np.abs(rc.epskk(k2, k3)).max()):.1e}')
