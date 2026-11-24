"""J12 / Track G2, script 4: the Ginsparg-Wilson reading of zero-in-a-neighbourhood Wilson terms.

Conventions: a = 1, GW relation with a gamma5-commuting R:  {g5, D} = 2 D g5 R D.  For D = i gamma.v + W (W scalar)
the free solution is R0 = W/(v^2+W^2).

Claims tested (asserts):
 (a) Free, 4D.  Cut-out Wilson (W = f(phat^2) = 0 for phat^2 <= lam0): R0 vanishes identically near p = 0 and is as
     smooth as W (Gevrey), so the free operator is a GW operator with a local R.  Ordinary Wilson: R0 -> 1/2 but
     (R0 - 1/2)/t^2 depends on the direction of p = t n (contains sum p_mu^4/p^2): R0 is not smooth at 0, its kernel
     has a power-law tail.
 (b) First order in the gauge coupling, 4D, D[U] = D_naive[U] + f(-Delta[U]).  The O(g) GW condition at p' = 0
     requires  M_mu(p) := g5 W1_mu(0,p) - D1_mu(0,p) g5 R0(p) D0(p) = 0 if R1 is bounded.
     M is longitudinally zero (sum_mu khat_mu M_mu = 0, the Ward identity) but not zero: it has a g5 sigma_{mu nu} part.
     Solving the O(g) condition for R1(p',p) at p' = t e gives |R1| ~ 1/t: no local R[U] exists at O(g).
 (c) Non-perturbative, 2D U(1).  D' = D_ov (1 + (R' - 1/2) D_ov)^{-1},  R' = r(-Delta[U]) with r = 0 for lam <= lam0,
     r = 1/2 for lam >= lam1 (lam0, lam1 = 0.8, 3; Chiu's general solution, hep-lat/9806019 eq. (gen_soln), with D_c from the overlap).
     (i) GW with R' holds to machine precision, D' is g5-hermitian; (ii) free: the g5-even part of D'(p) vanishes
     identically for phat^2 <= lam0, D'(p) is invertible for p != 0 (one species); (iii) charge-Q background:
     ker D' = ker D_ov, |Q| zero modes of one chirality, and -Tr(g5 R' D') = n_+ - n_- (index from the R'-weighted
     anomaly, which lives where R' != 0, i.e. at large covariant-Laplacian eigenvalue); (iv) 1 + (R'-1/2) D_ov is
     invertible with a gap for free and smooth fields (locality); (v) in the background the g5-even part does NOT
     annihilate the low non-zero modes: exact evanescence is a free-field property, the protection is the GW symmetry.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "trackG"))
import numpy as np
from common import CutWilson, smooth_step, laplacian_2d, torus_l1
import g3_selfenergy_4d as g3

g, g5, one = g3.g, g3.g5, g3.one
cw = CutWilson(0.5, 2.0)

def lam(p): return np.sum(4 * np.sin(np.asarray(p) / 2) ** 2, axis=-1)
def D0(p, W): return sum(1j * g[mu] * np.sin(p[mu]) for mu in range(4)) + W(p) * one
def R0(p, W):
    v2 = np.sum(np.sin(p) ** 2); w = W(p); return w / (v2 + w * w)
Wcut = lambda p: float(cw.f(np.array([lam(p)]))[0])
Wwil = lambda p: float(np.sum(1 - np.cos(p)))

# ---------------- (a) free GW ----------------
rng = np.random.default_rng(3)
for _ in range(20):
    p = rng.uniform(-np.pi, np.pi, 4)
    for W in (Wcut, Wwil):
        D = D0(p, W); R = R0(p, W)
        assert np.max(np.abs(g5 @ D + D @ g5 - 2 * R * D @ g5 @ D)) < 1e-12
nvec = [np.array([1, 0, 0, 0.]), np.array([1, 1, 1, 1.]) / 2, np.array([1, 1, 0, 0]) / np.sqrt(2)]
print("(a) free GW relation holds with R0 = W/(v^2+W^2) for both operators")
for t in (0.2, 0.1, 0.05):
    rc = [R0(t * n, Wcut) for n in nvec]; rw = [(R0(t * n, Wwil) - 0.5) / t ** 2 for n in nvec]
    print(f"    t={t}: cut-out R0(t n) = {rc}   Wilson (R0-1/2)/t^2 along e1, diag4, diag2: " + " ".join(f"{x:+.5f}" for x in rw))
    assert max(abs(x) for x in rc) == 0.0
assert abs(rw[0] - rw[1]) > 0.05
print("    cut-out: R0 = 0 identically near 0 (smooth); Wilson: direction-dependent O(p^2) term -> R0 not smooth at 0")

# ---------------- (b) O(g) obstruction ----------------
naive = g3.wilson(r=0.0, M=0.0, name="naive")
def D1(mu, pout, pin):          # vertex pin -> pout of D_naive[U] + f(-Delta[U])
    s = 2 * np.sin((pout[mu] + pin[mu]) / 2)
    return naive.V(mu, pout, pin) + float(cw.dd1(np.array([lam(pout)]), np.array([lam(pin)]))[0]) * s * one
def W1(mu, pout, pin):
    s = 2 * np.sin((pout[mu] + pin[mu]) / 2)
    return float(cw.dd1(np.array([lam(pout)]), np.array([lam(pin)]))[0]) * s * one
sig = lambda m, n: 0.5j * (g[m] @ g[n] - g[n] @ g[m])
worst_long, best = 0, 0
z = np.zeros(4)
for _ in range(200):
    p = rng.uniform(-np.pi, np.pi, 4)
    Dp = D0(p, Wcut); Rp = R0(p, Wcut)
    Ms = [g5 @ W1(mu, z, p) - D1(mu, z, p) @ g5 * Rp @ Dp for mu in range(4)]
    khat = 2 * np.sin(-p / 2)
    worst_long = max(worst_long, np.max(np.abs(sum(khat[mu] * Ms[mu] for mu in range(4)))))
    s5 = max(abs(np.trace(g5 @ sig(m, n) @ Ms[mu]) / 4) for mu in range(4) for m in range(4) for n in range(m + 1, 4))
    best = max(best, s5)
print(f"(b) O(g) GW condition at p'=0: max|sum_mu khat_mu M_mu| = {worst_long:.1e} (Ward), max g5 sigma part of M = {best:.3f}")
assert worst_long < 1e-12 and best > 0.05
# R1(p',p) needed for p' = t e -> 0
p = np.array([2.1, -1.3, 0.7, 2.6]); e = np.array([0.3, 0.5, -0.2, 0.4]); e /= np.linalg.norm(e); mu = 1
Dp = D0(p, Wcut); Rp = R0(p, Wcut)
out = []
for t in (0.1, 0.03, 0.01, 0.003):
    pp = t * e; Dq = D0(pp, Wcut); Rq = R0(pp, Wcut)
    X = (g5 @ D1(mu, pp, p) + D1(mu, pp, p) @ g5) - 2 * (D1(mu, pp, p) @ g5 * Rp @ Dp + Dq @ g5 * Rq @ D1(mu, pp, p))
    R1 = g5 @ np.linalg.inv(Dq) @ X @ np.linalg.inv(Dp) / 2
    assert np.max(np.abs(2 * Dq @ g5 @ R1 @ Dp - X)) < 1e-9 * max(1, np.max(np.abs(X)))
    out.append(np.max(np.abs(R1)))
print("    |R1(t e, p)| for t = 0.1, 0.03, 0.01, 0.003: " + " ".join(f"{x:.3e}" for x in out) + "  (t |R1|: "
      + " ".join(f"{x * t:.3f}" for x, t in zip(out, (0.1, 0.03, 0.01, 0.003))) + ")")
assert out[-1] * 0.003 > 0.5 * out[-2] * 0.01 and out[-1] > 20 * out[0]
print("    -> R1 ~ 1/t: the O(g) GW relation has no bounded (local) R1")

# ---------------- (c) 2D non-perturbative: D' = D_ov (1 + (R'-1/2) D_ov)^{-1} ----------------
s1 = np.array([[0, 1], [1, 0]], dtype=complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0]); sg = [s1, s2]
lam0, lam1 = 0.8, 3.0          # lowest non-zero free momentum on L = 8 has phat^2 = 0.586 < lam0
rfun = lambda l: 0.5 * smooth_step((np.asarray(l) - lam0) / (lam1 - lam0))

def dirac_w(U, m0):
    L = U.shape[1]; V = L * L; idx = lambda a, b: (a % L) * L + (b % L)
    D = np.zeros((2 * V, 2 * V), dtype=complex)
    for a in range(L):
        for b in range(L):
            i = idx(a, b); D[2*i:2*i+2, 2*i:2*i+2] += (2 - m0) * np.eye(2)
            for mu, (da, db) in enumerate(((1, 0), (0, 1))):
                j = idx(a + da, b + db); u = U[mu, a, b]
                D[2*i:2*i+2, 2*j:2*j+2] += (sg[mu] - np.eye(2)) / 2 * u
                D[2*j:2*j+2, 2*i:2*i+2] += (-sg[mu] - np.eye(2)) / 2 * np.conj(u)
    return D

def build(U):
    L = U.shape[1]; V = L * L; G5 = np.kron(np.eye(V), s3)
    H = G5 @ dirac_w(U, 1.0); ev, vec = np.linalg.eigh(H)
    Dov = np.eye(2 * V) + G5 @ (vec * np.sign(ev)) @ vec.conj().T
    el, vl = np.linalg.eigh(laplacian_2d(U)); Rs = (vl * rfun(el)) @ vl.conj().T
    Rp = np.kron(Rs, np.eye(2))
    A = np.eye(2 * V) + (Rp - 0.5 * np.eye(2 * V)) @ Dov
    Dp = Dov @ np.linalg.inv(A)
    return G5, Dov, Rp, A, Dp, np.min(np.abs(ev))

def links(L, Q, noise, rng):
    U = np.ones((2, L, L), dtype=complex)
    x1, x2 = np.meshgrid(np.arange(L), np.arange(L), indexing='ij')
    U[1] = np.exp(2j * np.pi * Q * x1 / L ** 2)
    U[0] = np.where(x1 == L - 1, np.exp(-2j * np.pi * Q * x2 / L), 1.0)
    return U * np.exp(1j * noise * rng.normal(size=(2, L, L)))

# (ii) free, momentum space (2D formulas)
def free_ops(p):
    v = np.sin(p); lw = np.sum(1 - np.cos(p)) - 1.0     # Wilson kernel with m0 = 1
    Dw = sum(1j * sg[m] * v[m] for m in range(2)) + lw * np.eye(2)
    Hh = s3 @ Dw; ev, vec = np.linalg.eigh(Hh)
    Dov = np.eye(2) + s3 @ (vec * np.sign(ev)) @ vec.conj().T
    r = float(rfun(lam(p)))
    return Dov, Dov @ np.linalg.inv(np.eye(2) + (r - 0.5) * Dov), r
mx_even_in, min_sv = 0, 1e9
for p in rng.uniform(-np.pi, np.pi, (4000, 2)):
    Dov, Dp, r = free_ops(p)
    even = (Dp + s3 @ Dp @ s3) / 2
    if lam(p) <= lam0: mx_even_in = max(mx_even_in, np.max(np.abs(even)))
    if lam(p) > 0.05: min_sv = min(min_sv, np.min(np.linalg.svd(Dp, compute_uv=False)) / np.sqrt(lam(p)))
corner = [free_ops(np.array(c))[1] for c in ((np.pi, 0), (0, np.pi), (np.pi, np.pi))]
print(f"(c-ii) free D': max|g5-even part| for phat^2 <= lam0: {mx_even_in:.1e}; min_p s_min(D'(p))/|phat| = {min_sv:.3f}; "
      f"doubler values s_min = " + " ".join(f"{np.min(np.linalg.svd(c, compute_uv=False)):.3f}" for c in corner))
assert mx_even_in < 1e-14 and min_sv > 0.1 and all(np.min(np.linalg.svd(c, compute_uv=False)) > 0.5 for c in corner)

# free kernel of D' (momentum-space formula on a fine grid): faster than any power, slower than exponential
Mg = 256; ps = 2 * np.pi * np.arange(Mg) / Mg
Dgrid = np.zeros((Mg, Mg, 2, 2), dtype=complex)
for i, a in enumerate(ps):
    for j, b in enumerate(ps):
        if i == 0 and j == 0: continue
        Dgrid[i, j] = free_ops(np.array([a, b]))[1]
kern = np.abs(np.fft.fft2(Dgrid, axes=(0, 1))).max(axis=(2, 3)) / Mg ** 2
kx = [np.max(kern[n:n + 4, 0]) for n in (4, 16, 32, 64)]
print("(c-ii) free D'(x) along an axis, |x| = 4, 16, 32, 64: " + " ".join(f"{x:.1e}" for x in kx))
assert kx[3] < 1e-3 * kx[0]

L = 8
for name, U in (("free", np.ones((2, L, L), dtype=complex)), ("Q=1", links(L, 1, 0.1, rng)), ("Q=2", links(L, 2, 0.1, rng)),
                ("Q=-1 noisy", links(L, -1, 0.3, rng))):
    G5, Dov, Rp, A, Dp, hgap = build(U)
    gw = np.max(np.abs(G5 @ Dp + Dp @ G5 - 2 * Dp @ G5 @ Rp @ Dp))
    herm = np.max(np.abs(G5 @ Dp @ G5 - Dp.conj().T))
    svA = np.min(np.linalg.svd(A, compute_uv=False))
    # zero modes
    ev, vec = np.linalg.eigh(Dp.conj().T @ Dp); zm = vec[:, ev < 1e-10]
    evo = np.linalg.eigvalsh(Dov.conj().T @ Dov); nzo = int(np.sum(evo < 1e-10))
    chir = np.real(np.diag(zm.conj().T @ G5 @ zm)) if zm.shape[1] else np.array([])
    npl, nmi = int(np.sum(chir > 0.5)), int(np.sum(chir < -0.5))
    ind = -np.trace(G5 @ Rp @ Dp).real
    # (v) evanescence of the g5-even part on the lowest non-zero modes
    Wev = (Dp + G5 @ Dp @ G5) / 2
    low = vec[:, (ev > 1e-10)][:, :4]
    ratio = np.linalg.norm(Wev @ low, axis=0) / np.sqrt(ev[ev > 1e-10][:4])
    # locality
    dist = np.kron(torus_l1(L), np.ones((2, 2)))
    prof = [np.max(np.abs(Dp[dist == n])) for n in range(0, L + 1, 2)]
    print(f"(c) {name:10s}: GW resid {gw:.1e}, g5-herm {herm:.1e}, s_min(A) = {svA:.3f}, min|eig H_w| = {hgap:.3f}; "
          f"zero modes {zm.shape[1]} (overlap {nzo}), n+ = {npl}, n- = {nmi}, -Tr g5 R'D' = {ind:+.6f}")
    print(f"      |g5-even part of D' on lowest non-zero modes| / |D' eigenvalue|: " + " ".join(f"{x:.2e}" for x in ratio)
          + ";  max|D'(x,y)| at |x-y|_1 = 0,2,..,8: " + " ".join(f"{x:.1e}" for x in prof))
    assert gw < 1e-10 and herm < 1e-10 and zm.shape[1] == nzo and abs(ind - (npl - nmi)) < 1e-8
    if name == "free":
        assert np.max(ratio) < 1e-12        # free: exactly evanescent on the low modes
    else:
        assert npl * nmi == 0 and npl + nmi == abs(int(name.split('=')[1].split()[0])) and svA > 0.05
        assert np.max(ratio) > 1e-3
L = 16
dist = np.kron(torus_l1(L), np.ones((2, 2)))
for name, U in (("free L=16", np.ones((2, L, L), dtype=complex)), ("Q=1 L=16", links(L, 1, 0.1, rng))):
    G5, Dov, Rp, A, Dp, hgap = build(U)
    prof = [np.max(np.abs(Dp[dist == n])) for n in range(0, L + 1, 2)]
    svA = np.min(np.linalg.svd(A, compute_uv=False))
    print(f"(c-iv) {name}: s_min(A) = {svA:.3f}; max|D'(x,y)| at |x-y|_1 = 0,2,..,16: " + " ".join(f"{x:.1e}" for x in prof))
    assert svA > 0.3 and prof[-1] < 0.05 * prof[1]
print("ALL CHECKS PASSED")
