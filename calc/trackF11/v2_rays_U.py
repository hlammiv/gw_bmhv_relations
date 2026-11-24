"""v2: ray limits of the TRANSVERSELY POLARIZED odd triangle and box (J1 item; analogue of F5 Theorem 1, L(w), and of
the F6 box theorem, which are for 4D polarizations only).

Rays khat_i = s v_i, V = sum v_i != 0, s -> 0, fixed 4D momenta, omega = 1.  U_j^a = amplitude with leg j transversely
polarized along direction a (other legs 4D).  The bulk Ward identity (exact at Khat != 0) fixes only the projection
khat_j . U_j = contact_j - k_j . A, which has a finite limit, so U_j ~ 1/s.  Tested here:
  H:  U_j^a = (Khat^a / Khat^2) X_j + o(1/s),  X_j a momentum polynomial INDEPENDENT of the ray (of v and of w),
i.e. in the ray limit the transverse current is longitudinal in transverse space and depends only on the total
transverse momentum (the Goldstone--Wilczek / inflow form), with the 4D tensor X_j the same on every ray.
Measured per ray and s:  perp_j = |U_j - Khat (Khat.U_j)/Khat^2| / |U_j|  (H: -> 0),  X_j(s) = Khat.U_j,
and for the box the WI value (contact_j - k_j.A)/w_j against X_j.
Triangle (both orientations): expected X_j = -3 C eps k k  (the covariant anomaly; F5: k_j.Gamma -> 3 w_j C eps k k).
Box (colour-ordered): X_j fitted to eps.(sum_i c_i k_i).
Precision control: the smallest s is repeated in a rotated embedding (Gram-only amplitudes, different rounding).

Usage: python3 v2_rays_U.py T|B [order]
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from tf11_common import tc, amp, box_r, check, finish, fit3, epsv
from tf10_common import tri_sum, coef

part = sys.argv[1] if len(sys.argv) > 1 else 'T'
order = int(sys.argv[2]) if len(sys.argv) > 2 else (20 if part == 'T' else 6)
tc.TSUB = 4
w = 1.0
C = 1j / (12 * np.pi**2)
SS = [0.1, 0.03, 0.01, 0.003, 0.001]


def rot3(th, ph):
    a = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1.0]])
    b = np.array([[1.0, 0, 0], [0, np.cos(ph), -np.sin(ph)], [0, np.sin(ph), np.cos(ph)]])
    return b @ a


def embed(v, R):
    """embed transverse vectors v (N, d<=3) into 3 directions and rotate."""
    v3 = np.zeros((v.shape[0], 3)); v3[:, :v.shape[1]] = v
    return v3 @ R.T


def decompose(Ua, K):
    """Ua: array (d, ...) over transverse directions; returns X = K.U, perp fraction."""
    X = np.tensordot(K, Ua, axes=(0, 0))
    par = np.einsum('a,...->a...', K, X) / (K @ K)
    return X, np.linalg.norm(Ua - par) / np.linalg.norm(Ua)


if part == 'T':
    k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
    KS = [k1, k2, k3]
    pairs = {1: (k2, k3), 2: (k3, k1), 3: (k1, k2)}
    rays = [('T1 oblique, 2 dir', np.array([[1.0, 0.3], [-0.2, 0.8], [0.5, -0.4]])),
            ('T2 two bulk legs, oblique', np.array([[0.7, -0.6], [0.4, 0.9], [0.0, 0.0]])),
            ('T3 w outside [0,1]', np.array([[2.0, 0.0], [-1.0, 0.5], [-0.6, -0.3]]))]
    R = rot3(0.7, 0.4)
    for name, v in rays:
        V = v.sum(0); wv = v @ V / (V @ V)
        print(f'\n{name}: v = {v.tolist()}, w = {np.round(wv, 4).tolist()}', flush=True)
        legs = [j for j in (1, 2, 3) if np.any(v[j - 1] != 0)]
        worst_perp = {}; Xs = {}
        for s in SS + ['rot']:
            t0 = time.time()
            if s == 'rot':
                kh = embed(SS[-1] * v, R); ss = SS[-1]
            else:
                kh = s * v; ss = s
            K = kh.sum(0)
            line = f'  s = {ss:<6g}{" (rotated 3-dir embedding)" if s == "rot" else ""}: '
            for j in legs:
                G, Us = tri_sum(KS, kh, w, order=order, U_leg=j)
                Ua = np.array(Us)
                X, perp = decompose(Ua, K)
                a, b = pairs[j]
                cX, resX = coef(X if j != 2 else X.T, a, b)
                Xs[(j, s)] = cX / C
                worst_perp[(j, s)] = perp
                # WI check: khat_j.U_j = -k_j.Gamma
                kG = np.tensordot(KS[j - 1], G, axes=(0, j - 1))
                kU = np.tensordot(kh[j - 1], Ua, axes=(0, 0))
                wi = np.abs(kG + kU).max() / np.abs(kG).max()
                line += f'leg {j}: perp {perp:.1e}, X/C = {cX.real/abs(C) if False else (cX/C).real:+.6f} (res {resX:.0e}), WI {wi:.0e};  '
            print(line + f'[{time.time()-t0:.0f}s]', flush=True)
        for j in legs:
            check(f'{name} leg {j}: U_j -> (Khat/Khat^2) X_j, perp -> 0 as s^2',
                  worst_perp[(j, 0.001)] < 3e-2 and worst_perp[(j, 0.001)] < worst_perp[(j, 0.01)] * 0.3,
                  f'perp at s = 0.01, 0.001: {worst_perp[(j, 0.01)]:.1e}, {worst_perp[(j, 0.001)]:.1e}')
            check(f'{name} leg {j}: X_j -> -3 C eps k k (ray-independent covariant value)', abs(Xs[(j, 0.001)] + 3) < 2e-2,
                  'X/C at s = ' + ', '.join(f'{s}: {Xs[(j, s)].real:+.5f}' for s in SS) + f'; rotated {Xs[(j, "rot")].real:+.5f}')
            check(f'{name} leg {j}: rotated embedding reproduces the smallest-s value', abs(Xs[(j, 'rot')] - Xs[(j, 0.001)]) < 1e-6,
                  f'{abs(Xs[(j, "rot")] - Xs[(j, 0.001)]):.1e}')

if part == 'B':
    kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
    r0 = box_r(kb)
    rays = [('B1 four bulk legs, 3 dir (F6 random oblique type)', np.array([[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [0.2, 0.3, 0.3]])),
            ('B2 two adjacent bulk legs, oblique', np.array([[0.8, 0.3], [-0.2, 0.7], [0, 0], [0, 0]])),
            ('B3 two opposite bulk legs, oblique', np.array([[0.8, 0.3], [0, 0], [-0.2, 0.7], [0, 0]])),
            ('B4 three bulk legs (1,2,3), collinear-free', np.array([[1.0, -0.4], [0.3, 0.9], [-0.5, 0.2], [0, 0]]))]
    R = rot3(0.7, 0.4)
    allX = {}

    def rolled(r, kh, j):
        sh = j - 1
        return np.roll(r, -sh, axis=0), np.roll(kh, -sh, axis=0)

    for name, v in rays:
        V = v.sum(0); wv = v @ V / (V @ V)
        print(f'\n{name}: w = {np.round(wv, 4).tolist()}', flush=True)
        legs = [j for j in (1, 2, 3, 4) if np.any(v[j - 1] != 0)]
        perps = {}; Xs = {}
        sl = SS[1:] if len(legs) > 3 else SS[1:]
        for s in sl + ['rot']:
            t0 = time.time()
            kh = embed(SS[-1] * v, R) if s == 'rot' else s * v
            ss = SS[-1] if s == 'rot' else s
            K = kh.sum(0)
            line = f'  s = {ss:<6g}{" (rotated)" if s == "rot" else ""}: '
            for j in legs:
                r, khr = rolled(r0, kh, j)
                Ua = np.array([amp(r, khr, w, pol=[a, None, None, None], order=order) for a in range(khr.shape[1])])
                X, perp = decompose(Ua, K)
                c, res = fit3(X, [kb[j - 1], kb[j % 4], kb[(j + 1) % 4]])
                Xs[(j, s)] = c * 48 * np.pi**2; perps[(j, s)] = perp
                line += f'leg {j}: perp {perp:.1e}, 48pi^2 X = ({Xs[(j, s)][0].real:+.5f}, {Xs[(j, s)][1].real:+.5f}, {Xs[(j, s)][2].real:+.5f}) res {res:.0e};  '
            print(line + f'[{time.time()-t0:.0f}s]', flush=True)
        # WI value (contact - k.A)/w_j at the smallest s (box 4D amplitude + contact triangles), against X_j
        s = SS[-1]; kh = s * v
        for j in legs:
            r, khr = rolled(r0, kh, j)
            A = amp(r, khr, w, order=order)
            kA = np.tensordot(r[-1] - r[0], A, axes=(0, 0))
            khA = np.vstack([khr[1:-1], khr[-1] + khr[0]]); rA = np.vstack([r[1:-1], r[0]])
            khB = np.vstack([khr[0] + khr[1], khr[2:]]); rB = r[1:]
            ct = -1j * (amp(rA, khA, w) - amp(rB, khB, w))
            c, res = fit3((ct - kA) / wv[j - 1], [kb[j - 1], kb[j % 4], kb[(j + 1) % 4]])
            cw = c * 48 * np.pi**2
            print(f'  WI at s = {s}: leg {j}: 48pi^2 (contact - k.A)/w_j = ({cw[0].real:+.5f}, {cw[1].real:+.5f}, {cw[2].real:+.5f}) res {res:.0e}'
                  f'  vs X_j ({Xs[(j, s)][0].real:+.5f}, {Xs[(j, s)][1].real:+.5f}, {Xs[(j, s)][2].real:+.5f})', flush=True)
            check(f'{name} leg {j}: WI projection (contact - k.A)/w_j = X_j at s = {s}', np.abs(cw - Xs[(j, s)]).max() < 3e-3 * np.abs(cw).max(),
                  f'{np.abs(cw - Xs[(j, s)]).max():.1e}')
        for j in legs:
            allX[(name, j)] = Xs[(j, SS[-1])]
            check(f'{name} leg {j}: perp -> 0 (U longitudinal in transverse space)',
                  perps[(j, SS[-1])] < 3e-2 and perps[(j, SS[-1])] < 0.3 * perps[(j, SS[2])],
                  f'perp at s = {SS[2]}, {SS[-1]}: {perps[(j, SS[2])]:.1e}, {perps[(j, SS[-1])]:.1e}')
            check(f'{name} leg {j}: rotated embedding reproduces the smallest-s X', np.abs(Xs[(j, 'rot')] - Xs[(j, SS[-1])]).max() < 1e-5,
                  f'{np.abs(Xs[(j, "rot")] - Xs[(j, SS[-1])]).max():.1e}')
    # ray independence of X_j (in the rotated frame of leg j, X_j is eps.(c1 k_j + c2 k_{j+1} + c3 k_{j+2}))
    print('\nX_j over rays (48 pi^2 c, smallest s):')
    for (name, j), c in allX.items():
        print(f'  {name[:3]} leg {j}: ({c[0].real:+.5f}, {c[1].real:+.5f}, {c[2].real:+.5f})')
    byleg = {}
    for (name, j), c in allX.items():
        byleg.setdefault(j, []).append(c)
    spread = max(np.abs(np.array(cs) - cs[0]).max() for cs in byleg.values())
    check('box: X_j is the same on every ray (ray-independent local tensor)', spread < 5e-3 * max(np.abs(c).max() for c in allX.values()),
          f'max spread {spread:.1e}')
finish()
