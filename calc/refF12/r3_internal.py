"""r3: triangle with one bulk leg (internal-leg subgraph of the worker's (c)), independent code (rc.py).
Momenta = worker's u3 (0.6 x the u2 set).  Tests: K.Gamma = 0 on the bulk leg and k.Gamma = 0 on the 4D legs at
every kappa = khat^2; F(kappa) = k1.Gamma/(3C eps k2 k3) -> 1 (covariant normalization |3C| = 1/4pi^2); the
small-kappa law F = 1 + c_F kappa ln kappa + O(kappa), c_F = sum k_i^2/(48 w^2), at w = 1 and w = 2.
Usage: python3 r3_internal.py n"""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import rc

n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
C = 1j / (12 * np.pi**2)
k2 = 0.6 * np.array([0.3, -0.5, 0.2, 0.7]); k3 = 0.6 * np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
K = [k1, k2, k3]
E23 = rc.epskk(k2, k3)


def tri1(kap, w):
    kh = np.array([[np.sqrt(kap)], [0.0], [0.0]])
    ra = rc.legs_r(K); rb = rc.legs_r([k1, k3, k2]); khb = kh[[0, 2, 1]]
    um = max(-18.0, np.log(kap) - 9)
    G = rc.amp(ra, kh, w, n=n, umin=um) + np.transpose(rc.amp(rb, khb, w, n=n, umin=um), (0, 2, 1))
    U = rc.amp(ra, kh, w, pol=[0, None, None], n=n, umin=um) + rc.amp(rb, khb, w, pol=[0, None, None], n=n, umin=um).T
    return G, U


for w in (1.0, 2.0):
    cF = (k1 @ k1 + k2 @ k2 + k3 @ k3) / (48 * w**2)
    kaps = [1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2] + ([0.3, 3.0] if w == 1.0 else [])
    Fs = []
    for kap in kaps:
        t0 = time.time()
        G, U = tri1(kap, w)
        kG = np.einsum('m,mxy->xy', k1, G)
        dB = np.abs(kG + np.sqrt(kap) * U).max() / np.abs(kG).max()
        d4 = max(np.abs(np.einsum('x,mxy->my', k2, G)).max(), np.abs(np.einsum('y,mxy->mx', k3, G)).max()) / np.abs(G).max()
        F, res = rc.coef(kG, k2, k3)
        F = F / (3 * C)
        Fs.append(F.real)
        print(f'w={w} kappa={kap:.0e}: F = {F.real:.9f} (im {F.imag:.0e}, non-eps res {res:.0e});  |k1.G + khat U|/|k1.G| = {dB:.1e};'
              f'  4D-leg WI {d4:.1e}  [{time.time() - t0:.0f}s]', flush=True)
    kq = np.array(kaps[:9]); Fq = np.array(Fs[:9])
    # F - 1 = A k ln k + B k + C2 k^2 ln k   (F(0) = 1 imposed) and the same with F(0) free
    M = np.vstack([kq * np.log(kq), kq, kq**2 * np.log(kq)]).T
    A, B, C2 = np.linalg.lstsq(M, Fq - 1, rcond=None)[0]
    M2 = np.vstack([np.ones_like(kq), kq * np.log(kq), kq, kq**2 * np.log(kq)]).T
    F0, A2, B2, _ = np.linalg.lstsq(M2, Fq, rcond=None)[0]
    print(f'  w={w}: c_F predicted {cF:.6f};  fit (F(0)=1): A = {A:.6f} (A/c_F = {A / cF:.4f}), B = {B:.4f};'
          f'  fit (F(0) free): F(0) = {F0:.9f}, A/c_F = {A2 / cF:.4f}', flush=True)
