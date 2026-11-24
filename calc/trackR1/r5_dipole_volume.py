"""Track R1, revision after referee (calc/refR1/ref2_gauged.py part B).

Gauged Wilson R_A(x,0) = g5{g5, D_W^-1}(x,0) in a Q = 0 dipole of FIXED physical size (not scaling with L),
at L = 96, 192, 384 (2D, r = 1, antiperiodic).  In r3 the dipole separation was L/4, so the probe points at
n <= 32 sat inside the dipole and the 'plateau' was a finite-size artefact.  Here:
  (i)   the tail decays as |x|^-1 = |x|^-(d-1) (n|R_A| constant to a few %), converged in L;
  (ii)  its amplitude is dominantly linear in the flux (eps 0.3 vs 0.15: ratio 2.2-2.3), i.e. the O(g) tail of r2
        plus ~15% higher orders; the |x|^-1 shape is the same at both fluxes.
Own dipole: +-eps*2pi flux, Gaussians of width 2.5, centres (0, +-5) (axis e2), probes along e1 (transverse) and e2 (axial).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from lat2d import links_from_plaquettes, periodic_gauss, wilson, s3

fails = []
def check(c, msg):
    print(("ok  " if c else "FAIL ") + msg)
    if not c: fails.append(msg)

def RA_profiles(L, eps, ns):
    V = L * L
    if eps == 0:
        th = np.zeros((L, L))
    else:
        r1 = periodic_gauss(L, (0, 5), 2.5); r2 = periodic_gauss(L, (0, L - 5), 2.5)
        th = 2 * np.pi * eps * (r1 / r1.sum() - r2 / r2.sum())
    U, _ = links_from_plaquettes(th)
    U = U.copy(); U[0][L - 1, :] *= -1; U[1][:, L - 1] *= -1
    D = wilson(U).tocsc()
    X = np.zeros((2 * V, 2), complex)
    lu = spla.splu(D) if L <= 192 else None
    for j in range(2):
        b = np.zeros(2 * V, complex); b[j] = 1.0
        if lu is not None:
            X[:, j] = lu.solve(b)
        else:
            # CG on the normal equations D^dag D x = D^dag b (cond ~ 1e4 here; GMRES was too slow at L = 384)
            Dh = D.conj().T.tocsr(); Dc = D.tocsr()
            N = spla.LinearOperator(D.shape, matvec=lambda v: Dh @ (Dc @ v), dtype=complex)
            x, info = spla.cg(N, Dh @ b, rtol=1e-13, atol=0, maxiter=20000)
            assert info == 0, info
            assert np.linalg.norm(Dc @ x - b) < 1e-10, np.linalg.norm(Dc @ x - b)
            X[:, j] = x
    G5 = sps.kron(sps.identity(V), s3)
    R = X + (G5 @ X) @ s3
    blk = np.abs(R).reshape(L, L, 2, 2).max(axis=(2, 3))
    return np.array([blk[n, 0] for n in ns]), np.array([blk[0, n] for n in ns])

ns = np.array([8, 12, 16, 24, 32, 48, 64, 96])
res = {}
for L in (96, 192, 384):
    use = ns[ns < L // 2]
    for eps in ((0.0, 0.3, 0.15) if L == 384 else (0.0, 0.3)):
        res[(L, eps)] = (use,) + RA_profiles(L, eps, use)
        u, tr, ax = res[(L, eps)]
        print(f"L={L:3d} eps={eps:.2f}  transverse |R_A(n e1,0)|: " + " ".join(f"{n}:{v:.2e}" for n, v in zip(u, tr)))
        print(f"                 axial      |R_A(n e2,0)|: " + " ".join(f"{n}:{v:.2e}" for n, v in zip(u, ax)))
        if eps > 0:
            pw = -np.diff(np.log(tr)) / np.diff(np.log(u))
            print("                 transverse local exponent: " + " ".join(f"{x:.2f}" for x in pw))
            print("                 n*|R_A| transverse: " + " ".join(f"{n*v:.3e}" for n, v in zip(u, tr)))
        sys.stdout.flush()

u192, t192, _ = res[(192, 0.3)]; u384, t384, _ = res[(384, 0.3)]
i32 = list(u384).index(32)
check(abs(t384[i32] / t192[list(u192).index(32)] - 1) < 0.06,
      "fixed-size dipole: |R_A(32 e1)| converges in L (L=192 vs 384 within 6%); no plateau (r3's plateau came from a dipole of size L/4)")
pw384 = -np.diff(np.log(t384)) / np.diff(np.log(u384))
check(np.all(pw384 > 0.9) and np.all(pw384 < 1.2), "L=384, eps=0.3: local exponent in [0.9, 1.2]: |x|^-(d-1) tail")
u15, t15, _ = res[(384, 0.15)]
pw15 = -np.diff(np.log(t15)) / np.diff(np.log(u15))
check(np.all(np.abs(pw15 - 1) < 0.06), "L=384, eps=0.15: local exponent = 1 within 0.06 for 8 <= n <= 96")
tf = res[(384, 0.0)][1]
check(np.all(t384[2:] > 30 * tf[2:]), "L=384: dipole tail exceeds the free |x|^-4 tail by > 30 for n >= 16")
ratio = t384 / t15
print("eps=0.30 / eps=0.15 transverse ratio: " + " ".join(f"{n}:{r:.3f}" for n, r in zip(u384, ratio)))
check(np.all((ratio > 2.0) & (ratio < 2.4)), "tail amplitude dominantly linear in the flux (ratio 2.0-2.4: O(g) plus <~15% higher orders)")
print("ALL CHECKS PASSED" if not fails else f"{len(fails)} FAILED")
sys.exit(1 if fails else 0)
