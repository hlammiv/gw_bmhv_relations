"""Track R1, script 4: representatives of each R-locality class on a 2D U(1) lattice (Chiu family) and the tautological
Wilson case.  What survives: GW relation, index, Jacobian (index) density, free continuum limit, boundedness of R.

Chiu family (hep-lat/9806019, D8(D)): D' = D_ov (1 + X D_ov)^{-1},  X = (R' - 1)/2,  R' = r(-Delta[U]) (x spin identity),
so D'^{-1} = D_ov^{-1} + X and D' obeys {g5,D'} = D' g5 R' D' for every U (our normalisation, overlap R = 1).
Representatives r(s), s in spec(-Delta[U]) in [0, 8]:
   C0  overlap           r = 1                      (contact)
   C0' ultralocal        r = 1 + s/8                (nearest-neighbour R')
   C1  exponential       r = 1/(1 + s/2)            (pole at phat^2 = -2)
   C2  Gevrey            r = S((s - 0.8)/2.2)       (vanishes on low modes; D8(D))
   C3s power, summable   r = 1 + sqrt(s)/2          (R'(p) = 1 + |phat|/2: tail |x|^-3 = |x|^-(d+1))
   C3u power, singular   r = 1 + 1/(2 sqrt(s))      (R'(p) ~ 1/(2|p|): tail |x|^-1 = |x|^-(d-1), BMHV-like but not evanescent)
   C5' propagator-range  r = 1 + 1/(4 s)            (R'(p) ~ 1/(4 p^2): tail ~ ln|x|, massive-fermion-like)
Measured for free (antiperiodic), Q = 1 localized bump and Q = 0 dipole backgrounds, L = 24:
   GW residual; s_min(1 + X D_ov); index -1/2 Tr g5 R' D'; density q(x) = -1/2 tr[g5 (R'D')(x,x)] vs theta(x)/2pi;
   ||R'|| (operator norm) on L = 16, 24, 32 (free, apbc): bounded or growing with L;
   free continuum test: |D'(p) - D_ov(p)|/|p| as p -> 0 (infinite-volume momentum formulas).
Tautological C5 (Wilson, R_A = g5{g5,D_W^{-1}}): -1/2 Tr g5 R_A D_W = 0 identically [P]; the density splits into a local
anomaly lump at the flux and a compensating spread-out part.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "trackG2"))
import numpy as np
from lat2d import background, wilson, laplacian, torus_dist, s1, s2, s3, I2
from common import smooth_step

ok = True
def check(c, msg):
    global ok
    print(("   ok  " if c else "  FAIL ") + msg); ok &= bool(c)

classes = [
    ("C0  overlap", lambda s: np.ones_like(s)),
    ("C0' ultralocal", lambda s: 1 + s / 8),
    ("C1  exponential", lambda s: 1 / (1 + s / 2)),
    ("C2  Gevrey", lambda s: smooth_step((s - 0.8) / 2.2)),
    ("C3s |p|, summable", lambda s: 1 + np.sqrt(np.maximum(s, 0)) / 2),
    ("C3u 1/|p|, singular", lambda s: 1 + 1 / (2 * np.sqrt(s))),
    ("C5' 1/p^2", lambda s: 1 + 1 / (4 * s)),
]

def apbc(U):
    U = U.copy(); L = U.shape[1]; U[0][L - 1, :] *= -1; U[1][:, L - 1] *= -1; return U

def overlap(U):
    L = U.shape[1]; V = L * L
    G5 = np.kron(np.eye(V), s3)
    H = G5 @ wilson(U, m0=-1.0).toarray()
    e, W = np.linalg.eigh(H)
    return G5, np.eye(2 * V) + G5 @ (W * np.sign(e)) @ W.conj().T

def chiu(U, G5, Dov, rfun):
    L = U.shape[1]; V = L * L
    el, vl = np.linalg.eigh(laplacian(U).toarray())
    Rs = (vl * rfun(el)) @ vl.conj().T
    Rp = np.kron(Rs, I2)
    A = np.eye(2 * V) + 0.5 * (Rp - np.eye(2 * V)) @ Dov
    Dp = Dov @ np.linalg.inv(A)
    return Rp, A, Dp, el

def density(G5, Rp, Dp):
    M = G5 @ Rp @ Dp
    d = np.einsum("ii->i", M).reshape(-1, 2).sum(axis=1)
    return -0.5 * d

L = 24; V = L * L; c = (12, 12)
d1, d2 = torus_dist(L, c[0] * L + c[1]); rad = np.sqrt(d1 ** 2 + d2 ** 2)
far = rad > 7
bg = {"free(apbc)": apbc(background(L, "free")[0]),
      "bump Q=1": apbc(background(L, "bump", Q=1, w=2.0, c=c)[0]),
      "dipole Q=0": apbc(background(L, "dipole", eps=0.5, w=2.0, c=c)[0])}
th = {"free(apbc)": np.zeros(V), "bump Q=1": background(L, "bump", Q=1, w=2.0, c=c)[1].ravel(),
      "dipole Q=0": background(L, "dipole", eps=0.5, w=2.0, c=c)[1].ravel()}
results = {}
for bname, U in bg.items():
    G5, Dov = overlap(U)
    qov = None
    print(f"--- background {bname}: total flux/2pi = {th[bname].sum() / (2 * np.pi):+.3f}")
    for cname, rf in classes:
        Rp, A, Dp, el = chiu(U, G5, Dov, rf)
        gw = np.max(np.abs(G5 @ Dp + Dp @ G5 - Dp @ G5 @ Rp @ Dp)) / max(1, np.max(np.abs(Dp)))
        smin = np.min(np.linalg.svd(A, compute_uv=False))
        q = density(G5, Rp, Dp).real
        idx = q.sum()
        if cname.startswith("C0  "): qov = q.copy()
        dev_theta = np.sum(np.abs(q + th[bname] / (2 * np.pi)))      # sign: index = -Q in these conventions
        dev_ov = np.sum(np.abs(q - qov))
        farw = np.sum(np.abs(q[far])) / max(np.sum(np.abs(q)), 1e-300)
        nrm = np.max(np.abs(rf(el)))
        results[(bname, cname)] = (gw, smin, idx, dev_theta, dev_ov, farw, nrm)
        print(f"   {cname:20s} GW res {gw:.1e}  s_min(A) {smin:.3f}  index {idx:+.6f}  sum|q + theta/2pi| {dev_theta:.3e}"
              f"  sum|q - q_ov| {dev_ov:.3e}  far-weight {farw:.3e}  ||R'|| {nrm:.2f}")

for (bname, cname), (gw, smin, idx, dt, dov, fw_, nrm) in results.items():
    pass
check(all(v[0] < 1e-10 for v in results.values()), "GW relation {g5,D'} = D' g5 R' D' holds for every class and background (it is algebraic)")
check(all(abs(v[2] - round(v[2])) < 1e-8 and round(v[2]) == round(results[(b, "C0  overlap")][2])
          for (b, cn), v in results.items()), "index -1/2 Tr g5 R'D' is the same integer as the overlap's for every class (ker D' = ker D_ov)")
check(abs(results[("bump Q=1", "C0  overlap")][2]) == 1 or abs(round(results[("bump Q=1", "C0  overlap")][2])) == 1, "Q = 1: |index| = 1")
for b in ("bump Q=1", "dipole Q=0"):
    loc = [results[(b, cn)][4] for cn, _ in classes[:5]]
    nonloc = [results[(b, cn)][4] for cn, _ in classes[5:]]
    print(f"   {b}: sum|q - q_ov| for C0'..C3s: " + " ".join(f"{x:.2e}" for x in loc[1:]) + " ; C3u, C5': " + " ".join(f"{x:.2e}" for x in nonloc))

# ---- norm of R' vs L (free, apbc): bounded classes vs growing
print("--- ||R'|| = max r(spec(-Delta)) on free apbc lattices")
grow = {}
for cname, rf in classes:
    vals = []
    for Ln in (16, 32, 64):
        k = (2 * np.arange(Ln) + 1) * np.pi / Ln
        s = (4 * np.sin(k[:, None] / 2) ** 2 + 4 * np.sin(k[None, :] / 2) ** 2).ravel()
        vals.append(np.max(np.abs(rf(s))))
    grow[cname] = vals
    print(f"   {cname:20s} L = 16, 32, 64: " + " ".join(f"{v:9.3f}" for v in vals))
check(all(abs(grow[cn][2] / grow[cn][0] - 1) < 0.05 for cn, _ in classes[:5]), "C0..C3s: ||R'|| bounded uniformly in L")
check((grow["C3u 1/|p|, singular"][2] - 1) / (grow["C3u 1/|p|, singular"][0] - 1) > 3.5 and (grow["C5' 1/p^2"][2] - 1) / (grow["C5' 1/p^2"][0] - 1) > 14,
      "C3u: ||R'|| ~ L, C5': ||R'|| ~ L^2 (unbounded: the mass-protection bound of Prop. mass fails)")

# ---- free continuum test (infinite volume momentum formulas)
print("--- free continuum test: |D'(p) - D_ov(p)| / |p| as p -> 0 along p = t (1, 0.6)")
def free_ops(p, rf):
    v = np.sin(p); b = np.sum(1 - np.cos(p)) - 1.0
    A = sum(1j * [s1, s2][m] * v[m] for m in range(2)) + b * I2
    om = np.sqrt(np.sum(v ** 2) + b * b)
    Dov = I2 + A / om
    r = float(rf(np.array([np.sum(4 * np.sin(p / 2) ** 2)]))[0])
    Dp = np.linalg.inv(np.linalg.inv(Dov) + 0.5 * (r - 1) * I2)
    return Dov, Dp
cont = {}
for cname, rf in classes:
    vals = []
    for t in (1e-2, 1e-3, 1e-4):
        p = t * np.array([1, 0.6]); Dov, Dp = free_ops(p, rf)
        vals.append(np.max(np.abs(Dp - Dov)) / np.linalg.norm(p))
    cont[cname] = vals
    print(f"   {cname:20s} t = 1e-2, 1e-3, 1e-4: " + " ".join(f"{v:.3e}" for v in vals))
check(all(cont[cn][2] < 1e-3 for cn, _ in classes[:5]), "C0..C3s: D'(p) = D_ov(p) + o(|p|): correct free continuum limit")
check(cont["C3u 1/|p|, singular"][2] > 0.1 and cont["C5' 1/p^2"][2] > 0.1,
      "C3u, C5': D'(p) - D_ov(p) = O(|p|): wrong free continuum limit (marginal/relevant gamma5-even term)")

# ---- continuum scaling of the density: smoother fields, L = 8 w
print("--- density vs continuum anomaly: sum_x |q(x) + theta(x)/2pi| for bump Q = 1 of width w on L = 8w (apbc)")
scal = {cn: [] for cn, _ in classes}; scal_ov = {cn: [] for cn, _ in classes}
for w in (1.5, 3.0, 4.5):
    Ls = int(8 * w); cc = (Ls // 2, Ls // 2)
    U, thb = background(Ls, "bump", Q=1, w=w, c=cc); U = apbc(U)
    # plaquette angle theta(x) sits at x + (1/2,1/2): average the four plaquettes around the site (removes an O(a/w) offset)
    thb = 0.25 * (thb + np.roll(thb, 1, 0) + np.roll(thb, 1, 1) + np.roll(np.roll(thb, 1, 0), 1, 1)); thb = thb.ravel()
    G5s, Dovs = overlap(U)
    for cname, rf in classes:
        Rp, A, Dp, el = chiu(U, G5s, Dovs, rf)
        q = density(G5s, Rp, Dp).real
        if cname.startswith("C0  "): qo = q.copy()
        scal[cname].append(np.sum(np.abs(q + thb / (2 * np.pi))))
        scal_ov[cname].append(np.sum(np.abs(q - qo)))
        del Rp, A, Dp
    del G5s, Dovs
print("   class                 sum|q + thetabar/2pi|: w = 1.5 (L=12), 3 (L=24), 4.5 (L=36), ratio 1.5/4.5 | sum|q - q_ov|: same w, ratio")
for cname, _ in classes:
    v = scal[cname]; u = scal_ov[cname]
    print(f"   {cname:20s}  {v[0]:.3e} {v[1]:.3e} {v[2]:.3e}  {v[0] / v[2]:5.2f}  |  {u[0]:.3e} {u[1]:.3e} {u[2]:.3e}  "
          + (f"{u[0] / u[2]:5.2f}" if u[2] > 0 else "  -"))
check(all(scal[cn][2] < scal[cn][1] < scal[cn][0] for cn, _ in classes[:5]) and scal["C0  overlap"][0] / scal["C0  overlap"][2] > 5,
      "C0..C3s: Jacobian density -> -F/2pi pointwise as the field is made smoother (overlap: L1 deviation ~ 1/w^2)")
check(all(scal_ov[cn][0] / scal_ov[cn][2] > 4 for cn, _ in classes[1:5]),
      "C0'..C3s: q' - q_ov -> 0 as the field is made smoother (ratio > 4 for w 1.5 -> 4.5)")
check(scal_ov["C3u 1/|p|, singular"][0] / scal_ov["C3u 1/|p|, singular"][2] < 1.5 and scal_ov["C5' 1/p^2"][2] > scal_ov["C5' 1/p^2"][0],
      "C3u: q' - q_ov does not decrease (stalls); C5': it grows: Jacobian density not that of the overlap in the continuum limit")

# ---- tautological C5: Wilson
print("--- tautological R_A = g5{g5, D_W^-1} (Wilson, massless, apbc)")
for bname in ("bump Q=1", "dipole Q=0"):
    U = bg[bname]; G5 = np.kron(np.eye(V), s3)
    D = wilson(U).toarray(); S = np.linalg.inv(D)
    RA = G5 @ (G5 @ S + S @ G5)
    q = density(G5, RA, D).real
    near = rad <= 4
    print(f"   {bname}: -1/2 Tr g5 R_A D_W = {q.sum():+.2e};  sum_(r<=4) q = {q[near].sum():+.4f}  (flux/2pi there {th[bname][near].sum() / (2 * np.pi):+.4f});"
          f"  sum_(r>4) q = {q[~near].sum():+.4f};  max_(r>7)|q| = {np.max(np.abs(q[far])):.2e}")
    if bname == "bump Q=1":
        check(abs(q.sum()) < 1e-9 and abs(q[near].sum()) < 0.3 * abs(th[bname][near].sum() / (2 * np.pi)),
              "Wilson tautological R: total = 0 exactly, and near the flux q carries < 30% of the flux (no index, no anomaly density)")

print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
