"""rays: box ray limits of the transversely polarized amplitude, own evaluator rq.py.
khat_i = s v_i (F11 v2_rays_U.py rays), omega = 1, F11 momenta.  X_j = Khat . U_j, U_j^a = box with leg j transversely
polarized along a (leg j put in slot 0); 48 pi^2 X_j fitted in eps.(k_j, k_{j+1}, k_{j+2});
perp_j = |U_j - Khat X_j/Khat^2| / |U_j|; and the WI projection 48 pi^2 (contact_j - k_j . A)/w_j.
Usage: python3 rays.py RAY h s [s ...]   RAY in B1 B2 B3 B4.   env: UMIN (-27), DU (0.2), HT"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import rq

ray = sys.argv[1]; h = float(sys.argv[2]); SS = [float(x) for x in sys.argv[3:]]
UMIN = float(os.environ.get('UMIN', -27)); DU = float(os.environ.get('DU', 0.2)); HT = float(os.environ.get('HT', 0.75 * h))
NOWI = os.environ.get('NOWI') == '1'
w = 1.0
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
r0 = rq.legs_r(kb)
v = np.array({'B1': [[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [0.2, 0.3, 0.3]],
              'B2': [[0.8, 0.3], [-0.2, 0.7], [0, 0], [0, 0]],
              'B3': [[0.8, 0.3], [0, 0], [-0.2, 0.7], [0, 0]],
              'B4': [[1.0, -0.4], [0.3, 0.9], [-0.5, 0.2], [0, 0]]}[ray], float)
V = v.sum(0); wv = v @ V / (V @ V)
legs = [j for j in range(4) if np.any(v[j] != 0)]
print(f'rays {ray} h={h} hT={HT} umin={UMIN} du={DU}, w = {np.round(wv, 4).tolist()}', flush=True)


def amp(r, kh, pol=None, hh=None):
    return rq.amp(r, kh, w, pol=pol, h=hh or h, umin=UMIN, du=DU)


for s in SS:
    kh = s * v; K = kh.sum(0)
    for j in legs:
        t0 = time.time()
        r = np.roll(r0, -j, axis=0); khr = np.roll(kh, -j, axis=0)
        Ua = np.array([amp(r, khr, pol=[a, None, None, None]) for a in range(kh.shape[1])])
        X = np.tensordot(K, Ua, axes=(0, 0))
        perp = np.linalg.norm(Ua - np.einsum('a,...->a...', K, X) / (K @ K)) / np.linalg.norm(Ua)
        c, res = rq.fit_eps(X, [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]]); c = c * 48 * np.pi**2
        line = (f'RESULT {ray} h={h} s={s:<6g} leg {j+1}: perp {perp:.2e}, 48pi^2 X = ({c[0].real:+.6f}, {c[1].real:+.6f}, '
                f'{c[2].real:+.6f}) res {res:.0e}')
        if not NOWI:
            A = amp(r, khr)
            kA = np.tensordot(r[-1] - r[0], A, axes=(0, 0))
            rA = np.vstack([r[1:3], r[0]]); khA = np.vstack([khr[1:3], khr[3] + khr[0]])
            rB = r[1:]; khB = np.vstack([khr[0] + khr[1], khr[2:]])
            ct = -1j * (amp(rA, khA, hh=HT) - amp(rB, khB, hh=HT))
            # exact WI at Khat != 0:  k.A + khat_j.U_j = contact
            kU = np.tensordot(khr[0], Ua, axes=(0, 0))
            wi = np.abs(kA + kU - ct).max() / np.abs(kA).max()
            cw, rw = rq.fit_eps((ct - kA) / wv[j], [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]]); cw = cw * 48 * np.pi**2
            line += (f'; WI projection 48pi^2 (contact-k.A)/w_j = ({cw[0].real:+.6f}, {cw[1].real:+.6f}, {cw[2].real:+.6f}); '
                     f'|k.A + khat.U - contact|/|k.A| = {wi:.1e}')
        print(line + f'  [{time.time()-t0:.0f}s]', flush=True)
