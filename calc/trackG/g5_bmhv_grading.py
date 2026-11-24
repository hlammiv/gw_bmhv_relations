"""Track G, script 5 (added in revision): what protects the fermion mass in BMHV.

Integer-dimension model of Track E with 2 physical + 4 extra dimensions (8x8 matrices):
  gbar_mu = sigma_mu x 1,  ghat_a = sigma_3 x Gamma_a (a=1..4),  g5 = sigma_3 x 1,  G = sigma_3 x Gamma_chi.
(Four extra dimensions, because ghat^a phat-slash ghat_a = (2 - dhat) phat-slash vanishes accidentally for dhat = 2.)
One-loop self-energy integrand  X(k) = V^M S(p+k) V'_M / k^2  with a SHARP momentum cutoff |k| < Lam (a regulator with a scale),
external p = (pbar, phat) with phat != 0 so that the evanescent kinetic block is visible.

Claims (asserted):
 (A) vector vertex gamma^M:               scalar and g5 parts of X vanish pointwise; kinetic parts do not.
 (B) chiral vertex P_L gbar^mu P_R:       scalar and g5 parts vanish pointwise AND the evanescent (hat) kinetic part vanishes
                                          pointwise (free partner, Prop. 2).
 (B') 'Alt' vertex gamma^M P_R (2004.14398): scalar and g5 parts still vanish pointwise, but the hat kinetic part does NOT
                                          (the 'sterile' chirality couples to the evanescent photon components).
 (C) counterexample: replace i phat-slash by the grading-EVEN evanescent term phat^2/Lam (it also vanishes on every
     physical momentum and commutes with g5).  With the vector vertex at p = 0 the scalar part is non-zero, has a fixed
     sign pointwise, and grows as a power of the cutoff (Lam^3 in 6 dimensions).
So: evanescence protects nothing; the grading gamma -> -gamma does, with or without a scale.
"""
import numpy as np

s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], dtype=complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0])
Gam = [np.kron(s1, s0), np.kron(s2, s0), np.kron(s3, s1), np.kron(s3, s2)]; Gchi = np.kron(s3, s3)
I4 = np.eye(4); I8 = np.eye(8)
gbar = [np.kron(s1, I4), np.kron(s2, I4)]; ghat = [np.kron(s3, G_) for G_ in Gam]; gam = gbar + ghat
g5 = np.kron(s3, I4); G = np.kron(s3, Gchi); PR = (I8 + g5) / 2; PL = (I8 - g5) / 2
for a in range(6):
    for b in range(6):
        assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * I8)
assert all(np.allclose(g5 @ m + m @ g5, 0) for m in gbar) and all(np.allclose(g5 @ m, m @ g5) for m in ghat)
assert all(np.allclose(G @ m + m @ G, 0) for m in gam)

rng = np.random.default_rng(11)
def ball(n, Lam):
    x = rng.normal(size=(n, 6)); x /= np.linalg.norm(x, axis=1)[:, None]
    return x * (Lam * rng.uniform(size=n) ** (1 / 6))[:, None]

def slash(q):
    return np.einsum('na,aij->nij', q, np.array(gam))

def parts(X):
    return dict(scalar=np.einsum('nii->n', X) / 8, g5=np.einsum('ij,nji->n', g5, X) / 8,
                kin_bar=np.einsum('ij,nji->n', gbar[0], X) / 8, kin_hat=np.einsum('ij,nji->n', ghat[0], X) / 8)

p = np.array([0.3, 0.2, 0.25, 0.1, 0.0, 0.0]); k = ball(20000, 2.0); q = p + k
S = -1j * slash(q) / np.sum(q**2, axis=1)[:, None, None]          # (i q-slash)^{-1}
k2 = np.sum(k**2, axis=1)[:, None, None]
verts = {"(A) vector": [(m, m) for m in gam],
         "(B) chiral P_L gbar P_R": [(PL @ m @ PR, PL @ m @ PR) for m in gbar],
         "(B') Alt gamma^M P_R": [(m @ PR, m @ PR) for m in gam]}
out = {}
for name, vs in verts.items():
    X = sum(np.einsum('ij,njk,kl->nil', v, S, w) for v, w in vs) / k2
    out[name] = {key: np.max(np.abs(val)) for key, val in parts(X).items()}
    print(f"{name:26s}", "  ".join(f"max|{key}| = {val:.2e}" for key, val in out[name].items()))
for name in verts:
    assert out[name]["scalar"] < 1e-12 and out[name]["g5"] < 1e-12
assert out["(A) vector"]["kin_bar"] > 1e-2      # (for the chiral vertices gbar^mu qbar-slash gbar_mu = (2 - 2) qbar-slash = 0 with two physical dimensions)
assert out["(A) vector"]["kin_hat"] > 1e-2
assert out["(B) chiral P_L gbar P_R"]["kin_hat"] < 1e-12
assert out["(B') Alt gamma^M P_R"]["kin_hat"] > 1e-2
# the Alt hat part survives angular averaging (it is a genuine phat-slash term, not a fluctuation): integrate
X = sum(np.einsum('ij,njk,kl->nil', v, S, w) for v, w in verts["(B') Alt gamma^M P_R"]) / k2
hat_int = np.mean(np.einsum('ij,nji->n', ghat[0], X) / 8); err = np.std(np.einsum('ij,nji->n', ghat[0], X).imag / 8) / np.sqrt(len(k))
print(f"    Alt: cutoff-integrated coefficient of ghat_1 (per unit ball volume) = {hat_int.imag:+.4f}i +- {err:.4f}")
assert abs(hat_int.imag) > 5 * err

print("(C) grading-even evanescent term  D = i pbar-slash + phat^2/Lam,  vector vertex, p = 0")
vals = []
for Lam in (1.0, 2.0, 4.0):
    kk = ball(20000, Lam); kb = np.zeros_like(kk); kb[:, :2] = kk[:, :2]
    w = np.sum(kk[:, 2:]**2, axis=1) / Lam
    Sinv_den = np.sum(kb**2, axis=1) + w**2
    Sev = (-1j * slash(kb) + w[:, None, None] * I8) / Sinv_den[:, None, None]
    X = sum(np.einsum('ij,njk,kl->nil', m, Sev, m) for m in gam) / np.sum(kk**2, axis=1)[:, None, None]
    sc = np.einsum('nii->n', X).real / 8
    vol = np.pi**3 / 6 * Lam**6 / (2 * np.pi)**6
    vals.append(np.mean(sc) * vol)
    print(f"   Lam = {Lam}: scalar part = {vals[-1]:+.4e}   (pointwise sign fixed: {np.all(sc >= 0) or np.all(sc <= 0)})")
    assert np.all(sc >= 0) or np.all(sc <= 0)
assert abs(vals[0]) > 1e-6 and 6 < vals[1] / vals[0] < 10 and 6 < vals[2] / vals[1] < 10
print(f"   ratios {vals[1]/vals[0]:.2f}, {vals[2]/vals[1]:.2f}  (Lam^3 -> 8)")
print("ALL CHECKS PASSED")
