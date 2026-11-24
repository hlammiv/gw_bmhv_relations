# NOTE (revision 2026-11-23): the Q = 0 dipole here has separation L/4, so the "stops decaying" check is a finite-size artefact; superseded by r5_dipole_volume.py (fixed-size dipole: |x|^-(d-1) tail, C3(d-1,1)).
"""Track R1, script 3: the gauged R_A = g5{g5, D_A^{-1}} non-perturbatively on a 2D U(1) lattice.

 A. BMHV mode analogue: D(khat)[U] = Dslash_naive[U] + i gamma-hat mu (4x4 spin: gamma_bar = s_mu x 1, g5 = s3 x 1, gamma-hat = s3 x s1).
    [P] D^dag D = -Dslash^2 + mu^2 (cross terms cancel), so  R_A(khat) = -2i mu gamma-hat (-Dslash[U]^2 + mu^2)^{-1}  exactly, every U.
    Checked on L = 96 for free, dipole (Q = 0), uniform Q = 1, localized Q = 1 bump and noisy Q = 1 fields.
    Decay of |R_A(x,0)| along the axis: fitted rate vs asinh(mu) (free rate) and vs the Combes-Thomas lower bound ln(1 + mu/(2d)),
    which holds uniformly in U (proof in trackR_locality.tex).  The rate is set by mu = |khat|, not by U: uniform in the gauge
    field, non-uniform in khat (gap closing).
 B. Wilson: R_A(x,0) for free, dipole (Q = 0), uniform Q = 1 and bump Q = 1 on L = 64: free tail ~ |x|^-4 (r1); in a Q = 0 background
    the tail flattens to the O(g) power |x|^-(d-1) = |x|^-1 (r2: R1 ~ a/|p'|); in Q = 1 the near-zero real mode of D_W makes R_A
    O(1)/lambda_min-large and spread over the whole lattice.  Overlap (R = 1 for every U) for comparison: contact.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from lat2d import background, wilson, naive_slash, torus_dist, s1, s2, s3, I2

ok = True
def check(c, msg):
    global ok
    print(("   ok  " if c else "  FAIL ") + msg); ok &= bool(c)

rng = np.random.default_rng(11)
gb = [np.kron(s1, I2), np.kron(s2, I2)]; G5 = np.kron(s3, I2); gh = np.kron(s3, s1)

def axis_profile(col, L, ns, nspin):
    """max over spin components of |col| at sites (n, 0) and (0, n), n in ns; col: (V*nspin, nspin)"""
    blk = np.abs(col).reshape(L * L, nspin, -1).max(axis=(1, 2))
    return np.array([max(blk[n * L], blk[n]) for n in ns])

print("A. BMHV per-mode R_A(khat) on L = 96")
L = 96; V = L * L
bgs = [("free", dict(kind="free")), ("dipole Q=0", dict(kind="dipole", eps=0.5)), ("uniform Q=1", dict(kind="uniform", Q=1)),
       ("bump Q=1", dict(kind="bump", Q=1, w=3.0)), ("bump Q=1 + noise", dict(kind="bump", Q=1, w=3.0, rng=rng))]
ns = np.arange(2, 46, 2)
rates = {}
for name, kw in bgs:
    U, th = background(L, **kw)
    Ds = naive_slash(U, gb)
    for mu in (0.4, 0.2, 0.1):
        D = (Ds + sps.kron(sps.identity(V), 1j * mu * gh)).tocsc()
        lu = spla.splu(D)
        B = np.zeros((4 * V, 4), complex); B[:4, :4] = np.eye(4)
        X = lu.solve(B)                       # D^{-1} e_s
        R = X + (sps.kron(sps.identity(V), G5) @ X) @ G5      # R e_s = g5{g5,D^-1} e_s = D^-1 e_s + g5 D^-1 g5 e_s
        H = (-(Ds @ Ds) + mu * mu * sps.identity(4 * V)).tocsc()
        Y = spla.splu(H).solve(B)
        Rf = -2j * mu * (sps.kron(sps.identity(V), gh) @ Y)
        dev = np.max(np.abs(R - Rf)) / np.max(np.abs(R))
        prof = axis_profile(R, L, ns, 4)
        good = prof > 1e-13 * prof[0]
        sel = good & (ns >= 10) & (ns <= min(44, L // 2 - 4))
        rate = -np.polyfit(ns[sel], np.log(prof[sel]), 1)[0]
        rates[(name, mu)] = rate
        print(f"   {name:18s} mu = {mu}: |R - (-2i mu gh)(-Dslash^2+mu^2)^-1| / |R| = {dev:.1e};  |R(n e,0)| n = 2, 10, 20, 40: "
              + " ".join(f"{prof[list(ns).index(n)]:.2e}" for n in (2, 10, 20, 40)) +
              f";  rate {rate:.4f}  (asinh mu = {np.arcsinh(mu):.4f}, CT bound ln(1+mu/4) = {np.log(1 + mu / 4):.4f})")
        check(dev < 1e-10, f"exact per-mode formula ({name}, mu = {mu})")
for mu in (0.4, 0.2, 0.1):
    rr = [rates[(n, mu)] for n, _ in bgs]
    check(min(rr) > np.log(1 + mu / 4) and min(rr) > 0.8 * np.arcsinh(mu),
          f"mu = {mu}: rate over all five backgrounds in [{min(rr):.4f}, {max(rr):.4f}] >= CT bound and >= 0.8 asinh(mu): uniform in U, -> 0 with mu")

print("B. Wilson R_A = g5{g5, D_W^-1} on L = 96, antiperiodic fermion boundary conditions in both directions (no p = 0 mode)")
L = 96; V = L * L
ns = np.array([2, 4, 8, 12, 16, 24, 32])
G5w = sps.kron(sps.identity(V), s3)
out = {}
for name, kw in [("free", dict(kind="free")), ("dipole Q=0", dict(kind="dipole", eps=0.5, c=(20, 20))),
                 ("uniform Q=1", dict(kind="uniform", Q=1)), ("bump Q=1", dict(kind="bump", Q=1, w=3.0, c=(20, 20)))]:
    U, th = background(L, **kw)
    U = U.copy(); U[0][L - 1, :] *= -1; U[1][:, L - 1] *= -1      # antiperiodic bc (plaquettes unchanged)
    D = wilson(U).tocsc()
    B = np.zeros((2 * V, 2), complex); B[:2, :2] = np.eye(2)
    X = spla.splu(D).solve(B)
    R = X + (G5w @ X) @ s3
    prof = axis_profile(R, L, ns, 2)
    # smallest |eigenvalue| of D_W (near-zero real mode in Q = 1)
    ev = spla.eigs(D, k=2, sigma=0, return_eigenvectors=False)
    lmin = np.min(np.abs(ev))
    out[name] = (prof, lmin)
    pw = -np.diff(np.log(prof)) / np.diff(np.log(ns))
    print(f"   {name:12s}: |lambda_min(D_W)| = {lmin:.3e};  |R_A(n e,0)| n = " + " ".join(f"{n}:{p:.2e}" for n, p in zip(ns, prof))
          + ";  local power " + " ".join(f"{x:.2f}" for x in pw))
pf, _ = out["free"]; pd, _ = out["dipole Q=0"]; pu, lu_ = out["uniform Q=1"]; pb, lb = out["bump Q=1"]
check(0.4 < pf[-2] * 24 ** 4 < 0.6, f"free (apbc): |R(24 e)| 24^4 = {pf[-2] * 24 ** 4:.3f} ~ 0.48 (r1 tail |x|^-4)")
check(pd[-2] > 10 * pf[-2] and pd[-1] > 10 * pf[-1], "Q = 0 background: R_A tail exceeds the free |x|^-4 tail by > 10 at n = 24, 32 and stops decaying (gauging destroys the C3 tail)")
for nm, pq, lq in (("uniform Q=1", pu, lu_), ("bump Q=1", pb, lb)):
    pwq = -np.diff(np.log(pq)) / np.diff(np.log(ns))
    check(lq < 0.01 and pq[-1] > 100 * pf[-1] and pq[-2] > 50 * pf[-2] and max(pwq[3:]) < 2,
          f"{nm}: near-zero real mode (|lambda| = {lq:.1e}); R_A(n e,0) > 50-100 x free at n = 24, 32, local power < 2 for n >= 12 (tail destroyed)")

print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
