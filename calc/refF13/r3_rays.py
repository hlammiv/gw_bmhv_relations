"""r3: ray limits khat_i = s v_i (Khat = s V != 0), referee code.
 T: Bose-symmetric triangle, leg j transversely polarized: U_j^a -> -(Khat^a/Khat^2) 3C eps k k ?  (C = i/12 pi^2)
    measured: perp_j = |U_j - Khat (Khat.U_j)/Khat^2|/|U_j|,  X_j/C with X_j = Khat.U_j;  WI k_j.Gamma + khat_j.U_j = 0.
 B: colour-ordered box, ray B2 (two adjacent bulk legs), leg j transverse: 48 pi^2 X_j in the basis eps.(k_j, k_j+1, k_j+2).
 L: 4D-polarized box on ray B2: A(s) - A(khat = 0) against eps^{mu nu rho sigma} (w2 + w4 - w1 - w3)/16 pi^2 (C11c box theorem).
Usage: python3 r3_rays.py T|B|L n [s ...]"""
import sys, time
import numpy as np
sys.path.insert(0, '.')
import rf13 as R
part = sys.argv[1]; n = int(sys.argv[2])
SS = [float(x) for x in sys.argv[3:]] or [0.01, 0.003, 0.001]
w = 1.0; C = 1j / (12 * np.pi**2)
UMIN = -26.0


def decompose(Ua, K):
    X = np.tensordot(K, Ua, axes=(0, 0))
    par = np.einsum('a,...->a...', K, X) / (K @ K)
    return X, np.linalg.norm(Ua - par) / np.linalg.norm(Ua)


if part == 'T':
    k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
    KS = [k1, k2, k3]; pairs = [(k2, k3), (k3, k1), (k1, k2)]
    v = np.array([[1.0, 0.3], [-0.2, 0.8], [0.5, -0.4]])
    V = v.sum(0); print('T1 ray, w =', np.round(v @ V / (V @ V), 4))
    ra = R.legs_r([k1, k2, k3]); rb = R.legs_r([k1, k3, k2])
    for s in SS:
        t0 = time.time()
        kh = s * v; khb = kh[[0, 2, 1]]; K = kh.sum(0)
        G = R.amp(ra, kh, w, n=n, umin=UMIN) + np.transpose(R.amp(rb, khb, w, n=n, umin=UMIN), (0, 2, 1))
        line = f'  s = {s:<6g}: '
        for j in range(3):
            posb = [0, 2, 1][j]
            Us = []
            for a in range(2):
                pa = [None] * 3; pa[j] = a; pb = [None] * 3; pb[posb] = a
                Ua = R.amp(ra, kh, w, pol=pa, n=n, umin=UMIN); Ub = R.amp(rb, khb, w, pol=pb, n=n, umin=UMIN)
                Us.append(Ua + (Ub.T if j == 0 else Ub))
            Ua = np.array(Us)
            X, perp = decompose(Ua, K)
            a_, b_ = pairs[j]
            E = np.einsum('xyab,a,b->xy', R.EPS, a_, b_)
            Xm = X if j != 1 else X.T          # leg 2: remaining (mu1, mu3) -> slots (k3, k1) ordering
            cX = np.sum(Xm * E) / np.sum(E * E)
            kG = np.tensordot(KS[j], G, axes=(0, j)); kU = np.tensordot(kh[j], Ua, axes=(0, 0))
            wi = np.abs(kG + kU).max() / np.abs(kG).max()
            line += f'leg {j+1}: perp {perp:.1e}, X/C = {(cX / C).real:+.6f} (res {np.linalg.norm(Xm - cX*E)/np.linalg.norm(Xm):.0e}), WI {wi:.0e};  '
        print(line + f'[{time.time()-t0:.0f}s]', flush=True)

if part in ('B', 'L'):
    kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
    r0 = R.legs_r(kb)
    v = np.array([[0.8, 0.3], [-0.2, 0.7], [0, 0], [0, 0]])
    V = v.sum(0); wv = v @ V / (V @ V); print('B2 ray, w =', np.round(wv, 4))
    if part == 'L':
        A0 = R.amp(r0, np.zeros((4, 1)), w, n=n)
        pred = R.EPS * (wv[1] + wv[3] - wv[0] - wv[2]) / (16 * np.pi**2)
        for s in SS:
            t0 = time.time()
            A = R.amp(r0, s * v, w, n=n, umin=UMIN)
            dA = A - A0
            c = np.sum(dA * R.EPS) / 24
            print(f'  s = {s}: A - A4D = c eps, c 16 pi^2 = {(c*16*np.pi**2).real:+.6f}{(c*16*np.pi**2).imag:+.1e}i (res {np.linalg.norm(dA - c*R.EPS)/np.linalg.norm(dA):.1e}),'
                  f' prediction (w2+w4-w1-w3) = {wv[1]+wv[3]-wv[0]-wv[2]:+.6f}  [{time.time()-t0:.0f}s]', flush=True)
    else:
        for s in SS:
            t0 = time.time()
            kh = s * v; K = kh.sum(0)
            line = f'  s = {s:<6g}: '
            for j in (0, 1):
                r = np.roll(r0, -j, axis=0); khr = np.roll(kh, -j, axis=0)
                Ua = np.array([R.amp(r, khr, w, pol=[a, None, None, None], n=n, umin=UMIN) for a in range(2)])
                X, perp = decompose(Ua, K)
                c, res = R.fit_eps(X, [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]])
                c = c * 48 * np.pi**2
                line += f'leg {j+1}: perp {perp:.1e}, 48pi^2 X = ({c[0].real:+.5f}, {c[1].real:+.5f}, {c[2].real:+.5f}) res {res:.0e};  '
            print(line + f'[{time.time()-t0:.0f}s]', flush=True)
