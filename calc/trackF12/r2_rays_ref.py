"""r2 (J1c, second code): ray limits of the transversely polarized amplitudes with the REFEREE code calc/refF13/rf13.py,
for the rays that F11 computed with one code only: box rays B1 (four bulk legs, three directions), B3 (two opposite),
B4 (three bulk legs) [B2 as a control, already two-code], triangle rays T2, T3, and the box with TWO transversely
polarized legs (F11 v4: adjacent (1,2) and opposite (1,3)).  Ray vectors, momenta, omega = 1 exactly as in
calc/trackF11/v2_rays_U.py and v4_rays_U2.py.

  B: X_j = Khat.U_j (U_j^a = box with leg j polarized along a), 48 pi^2 X_j in the basis eps.(k_j, k_j+1, k_j+2),
     perp_j = |U_j - Khat X_j/Khat^2|/|U_j|; optional WI projection 48 pi^2 (contact_j - k_j.A)/w_j at the last s.
  T: Bose-symmetric triangle, X_j/C, perp_j, bulk WI k_j.Gamma + khat_j.U_j = 0.
  U2: A^{ab}(s) against A^{00}(khat = 0) (one direction), off-diagonal A^{a != b}; khat = 0 value in d = 1, 2, 3.

Usage: python3 r2_rays_ref.py B RAY n [s ...] [--wi]     RAY in B1 B2 B3 B4
       python3 r2_rays_ref.py T RAY n [s ...]            RAY in T1 T2 T3
       python3 r2_rays_ref.py U2 CASE n [s ...]          CASE in adj opp
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'refF13'))
import numpy as np
import rf13 as R   # noqa: E402

args = [a for a in sys.argv[1:] if not a.startswith('--')]
WI = '--wi' in sys.argv
part, ray, n = args[0], args[1], int(args[2])
SS = [float(x) for x in args[3:]] or [0.01, 0.003, 0.001]
w = 1.0; C = 1j / (12 * np.pi**2)
UMIN = -26.0


def decompose(Ua, K):
    X = np.tensordot(K, Ua, axes=(0, 0))
    par = np.einsum('a,...->a...', K, X) / (K @ K)
    return X, np.linalg.norm(Ua - par) / np.linalg.norm(Ua)


kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
r0 = R.legs_r(kb)

if part == 'B':
    v = {'B1': [[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [0.2, 0.3, 0.3]],
         'B2': [[0.8, 0.3], [-0.2, 0.7], [0, 0], [0, 0]],
         'B3': [[0.8, 0.3], [0, 0], [-0.2, 0.7], [0, 0]],
         'B4': [[1.0, -0.4], [0.3, 0.9], [-0.5, 0.2], [0, 0]]}[ray]
    v = np.array(v, float); V = v.sum(0); wv = v @ V / (V @ V)
    legs = [j for j in range(4) if np.any(v[j] != 0)]
    print(f'{ray} ray (box, n = {n}), w = {np.round(wv, 4).tolist()}', flush=True)
    for s in SS:
        t0 = time.time()
        kh = s * v; K = kh.sum(0)
        line = f'RESULT {ray} n={n} s={s:<6g}: '
        for j in legs:
            r = np.roll(r0, -j, axis=0); khr = np.roll(kh, -j, axis=0)
            Ua = np.array([R.amp(r, khr, w, pol=[a, None, None, None], n=n, umin=UMIN) for a in range(kh.shape[1])])
            X, perp = decompose(Ua, K)
            c, res = R.fit_eps(X, [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]])
            c = c * 48 * np.pi**2
            line += f'leg {j+1}: perp {perp:.1e}, 48pi^2 X = ({c[0].real:+.5f}, {c[1].real:+.5f}, {c[2].real:+.5f}) res {res:.0e};  '
        print(line + f'[{time.time()-t0:.0f}s]', flush=True)
    if WI:
        s = SS[-1]; kh = s * v
        for j in legs:
            t0 = time.time()
            r = np.roll(r0, -j, axis=0); khr = np.roll(kh, -j, axis=0)
            A = R.amp(r, khr, w, n=n, umin=UMIN)
            kA = np.tensordot(r[-1] - r[0], A, axes=(0, 0))
            khA = np.vstack([khr[1:-1], khr[-1] + khr[0]]); rA = np.vstack([r[1:-1], r[0]])
            khB = np.vstack([khr[0] + khr[1], khr[2:]]); rB = r[1:]
            ct = -1j * (R.amp(rA, khA, w, n=2 * n, umin=UMIN) - R.amp(rB, khB, w, n=2 * n, umin=UMIN))
            c, res = R.fit_eps((ct - kA) / wv[j], [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]])
            c = c * 48 * np.pi**2
            print(f'RESULT {ray} WI s={s}: leg {j+1}: 48pi^2 (contact - k.A)/w_j = ({c[0].real:+.5f}, {c[1].real:+.5f}, {c[2].real:+.5f}) res {res:.0e}  [{time.time()-t0:.0f}s]', flush=True)

elif part == 'T':
    k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
    KS = [k1, k2, k3]; pairs = [(k2, k3), (k3, k1), (k1, k2)]
    v = {'T1': [[1.0, 0.3], [-0.2, 0.8], [0.5, -0.4]],
         'T2': [[0.7, -0.6], [0.4, 0.9], [0.0, 0.0]],
         'T3': [[2.0, 0.0], [-1.0, 0.5], [-0.6, -0.3]]}[ray]
    v = np.array(v, float); V = v.sum(0)
    legs = [j for j in range(3) if np.any(v[j] != 0)]
    print(f'{ray} ray (triangle, n = {n}), w =', np.round(v @ V / (V @ V), 4).tolist(), flush=True)
    ra = R.legs_r([k1, k2, k3]); rb = R.legs_r([k1, k3, k2])
    for s in SS:
        t0 = time.time()
        kh = s * v; khb = kh[[0, 2, 1]]; K = kh.sum(0)
        G = R.amp(ra, kh, w, n=n, umin=UMIN) + np.transpose(R.amp(rb, khb, w, n=n, umin=UMIN), (0, 2, 1))
        line = f'RESULT {ray} n={n} s={s:<6g}: '
        for j in legs:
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
            Xm = X if j != 1 else X.T
            cX = np.sum(Xm * E) / np.sum(E * E)
            kG = np.tensordot(KS[j], G, axes=(0, j)); kU = np.tensordot(kh[j], Ua, axes=(0, 0))
            wi = np.abs(kG + kU).max() / np.abs(kG).max()
            line += f'leg {j+1}: perp {perp:.1e}, X/C = {(cX / C).real:+.6f} (res {np.linalg.norm(Xm - cX*E)/np.linalg.norm(Xm):.0e}), WI {wi:.0e};  '
        print(line + f'[{time.time()-t0:.0f}s]', flush=True)

elif part == 'U2':
    legs, v = {'adj': ((0, 1), [[0.8, 0.3], [-0.2, 0.7], [0, 0], [0, 0]]),
               'opp': ((0, 2), [[0.8, 0.3], [0, 0], [-0.2, 0.7], [0, 0]])}[ray]
    v = np.array(v, float)

    def polv(a, b):
        p = [None] * 4; p[legs[0]] = a; p[legs[1]] = b
        return p
    t0 = time.time()
    A0 = {d: R.amp(r0, np.zeros((4, d)), w, pol=polv(0, 0), n=n, umin=UMIN) for d in (1, 2, 3)}
    dd = max(np.abs(A0[d] - A0[1]).max() for d in (2, 3)) / np.abs(A0[1]).max()
    E = lambda x, y: np.einsum('pqab,a,b->pq', R.EPS, x, y)
    B = np.array([E(kb[i], kb[j]).ravel() for i, j in [(0, 1), (0, 2), (1, 2)]]).T.astype(complex)
    c, *_ = np.linalg.lstsq(B, A0[1].ravel(), rcond=None)
    resl = np.linalg.norm(A0[1].ravel() - B @ c) / np.linalg.norm(A0[1])
    print(f'RESULT U2 {ray} n={n} khat=0: |A^00| = {np.abs(A0[1]).max():.6e}; d = 2,3 vs d = 1: {dd:.1e}; '
          f'local eps k k fit residual {resl:.3f}  [{time.time()-t0:.0f}s]', flush=True)
    for s in SS:
        t0 = time.time()
        M = {(a, b): R.amp(r0, s * v, w, pol=polv(a, b), n=n, umin=UMIN) for a in range(2) for b in range(2)}
        sc = np.abs(A0[1]).max()
        dev = max(np.abs(M[(0, 0)] - A0[1]).max(), np.abs(M[(1, 1)] - A0[1]).max()) / sc
        off = max(np.abs(M[(0, 1)]).max(), np.abs(M[(1, 0)]).max()) / sc
        print(f'RESULT U2 {ray} n={n} s={s:<5g}: |A^aa - A^00(khat=0)|/|A| = {dev:.2e}, |A^(a!=b)|/|A| = {off:.2e}  [{time.time()-t0:.0f}s]', flush=True)
else:
    raise SystemExit('part?')
