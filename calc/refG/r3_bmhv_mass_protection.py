"""Referee G, script 3: what protects the fermion mass in BMHV?  Integer-dimension model d = 4 + 4
(16x16 gammas: gbar_mu = gamma_mu x 1, ghat_a = gamma5 x gamma_a, g5 = gamma5 x 1; {g5,gbar}=0, [g5,ghat]=0).
(Four extra dimensions, not two: with dhat = 2 the contraction ghat^a phat-slash ghat_a = (2-dhat) phat-slash vanishes
accidentally and hides the effect in (B').)
The question put to the referee: in vector QED/QCD with BMHV there is no sterile partner; is the absence of an
additive mass then due to scalelessness (dimensional analysis), contradicting the author?
Test: evaluate the one-loop self-energy with a regulator that HAS a scale (sharp cutoff Lambda on the loop momentum,
Monte Carlo over the 8D ball) and look at the scalar and g5 parts.
 (A) vector theory, full-d vertex Gamma^M, D = i pbar-slash + i phat-slash: scalar and g5 parts of the INTEGRAND vanish
     identically (odd number of gammas), so no regulator can produce a mass; kinetic parts are non-zero.
 (B) chiral theory, vertex gbar_mu P_R: same, and in addition the hat-kinetic and the sterile blocks vanish identically.
 (B') chiral theory with the 'Alt' vertex gamma^M P_R of 2004.14398 (sterile field then couples through the evanescent
     photon components): the hat-kinetic block is NOT zero (the paper's 1/eps phat-slash P_R term), still no mass.
 (C) control: an evanescent term that is EVEN under gamma -> -gamma, D = i pbar-slash + phat^2/Lambda (Wilson term in the
     extra dimensions; vanishes on every 4D momentum just as i phat-slash does): scalar part non-zero and grows
     as a power of the cutoff.  Evanescence alone protects nothing; in DR this term would need the scale Lambda,
     and it is there that scalelessness enters.
 (D) two-loop rainbow and crossed chains: the integrand is again odd, scalar/g5 traces vanish pointwise.
"""
import numpy as np
I2 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1])
g4 = [np.kron(sy, s) for s in (sx, sy, sz)] + [np.kron(sx, I2)]
g5_4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I4 = np.eye(4); gbar = [np.kron(g, I4) for g in g4]; ghat = [np.kron(g5_4, s) for s in g4]; G6 = gbar + ghat; ND = 8
g5 = np.kron(g5_4, I4); E = np.eye(16, dtype=complex); PR = (E + g5) / 2; PL = (E - g5) / 2
for a in range(ND):
    for b in range(ND):
        assert np.allclose(G6[a] @ G6[b] + G6[b] @ G6[a], 2 * (a == b) * E)
assert all(np.allclose(g5 @ g + g @ g5, 0) for g in gbar) and all(np.allclose(g5 @ g, g @ g5) for g in ghat)
Gchi = np.kron(g5_4, g5_4)                     # anticommutes with all eight gammas: implements gamma -> -gamma
assert all(np.allclose(Gchi @ g + g @ Gchi, 0) for g in G6) and np.allclose(Gchi @ g5, g5 @ Gchi)

sl = lambda q: np.einsum('...a,aij->...ij', q, np.array(G6))
def S_bmhv(q): return np.linalg.inv(1j * sl(q))
def S_even(q, Lam):                          # D = i qbar-slash + qhat^2/Lam
    qb = q.copy(); qb[..., 4:] = 0
    return np.linalg.inv(1j * sl(qb) + (np.sum(q[..., 4:] ** 2, axis=-1) / Lam)[..., None, None] * E)

rng = np.random.default_rng(7)
def ball(n, Lam):
    v = rng.normal(size=(n, ND)); v /= np.linalg.norm(v, axis=1)[:, None]
    return v * (Lam * rng.uniform(size=n) ** (1 / ND))[:, None]
vol = lambda Lam: np.pi ** 4 / 24 * Lam ** 8 / (2 * np.pi) ** 8

def sigma(vl, vr, prop, p, Lam, n=60000, mph=0.3):
    """-(sum_M vl_M S(p+k) vr_M) / (k^2 + mph^2), sharp cutoff |k| < Lam; returns mean and max|pointwise| of components"""
    k = ball(n, Lam); S = prop(p + k); w = 1 / (np.sum(k ** 2, axis=1) + mph ** 2)
    integ = -sum(vl[M] @ S @ vr[M] for M in range(len(vl))) * w[:, None, None]
    comp = lambda X: dict(scalar=np.einsum('nii->n', integ @ X[0]) / 16, g5=np.einsum('nii->n', integ @ g5) / 16,
                          kin_bar=np.einsum('nij,ji->n', integ, gbar[0]) / 16, kin_hat=np.einsum('nij,ji->n', integ, ghat[0]) / 16,
                          hatRL=np.einsum('nij,ji->n', integ, ghat[0] @ PR) / 16)
    c = comp([E])
    return {k_: (vol(Lam) * np.mean(v), np.max(np.abs(v))) for k_, v in c.items()}

p = np.array([0.3, 0.0, 0.0, 0.0, 0.2, 0.0, 0.0, 0.0])          # external momentum with a small evanescent component, to see kin_hat
vec = (G6, G6); chi = ([PL @ g for g in gbar], [g @ PR for g in gbar]); alt = ([g @ PR for g in G6], [g @ PR for g in G6])   # psibar gamma^M P_R psi at both vertices
print("pointwise max |integrand component| and cutoff-integrated value (i x number for kinetic parts)")
for name, (vl, vr) in (("(A) vector, Gamma^M", vec), ("(B) chiral, gbar P_R", chi), ("(B') chiral 'Alt', Gamma^M P_R", alt)):
    for Lam in (1.0, 2.0):
        r = sigma(vl, vr, S_bmhv, p, Lam)
        print(f"  {name:30s} Lam={Lam:3.0f}: " + "  ".join(f"{k_}: max {v[1]:.1e}, int {v[0].imag if 'kin' in k_ or 'hat' in k_ else v[0].real:+.2e}" for k_, v in r.items()))
        assert r['scalar'][1] < 1e-10 and r['g5'][1] < 1e-10
        assert abs(r['kin_bar'][0]) > 1e-7
        if name.startswith("(B)"): assert r['kin_hat'][1] < 1e-12 and r['hatRL'][1] < 1e-12
        if name.startswith("(B')"): assert abs(r['hatRL'][0]) > 1e-7
print("(C) even evanescent term, D = i pbar-slash + phat^2/Lam, vector vertex, p = 0:")
vals = []
for Lam in (1.0, 2.0, 4.0):
    r = sigma(G6, G6, lambda q: S_even(q, Lam), np.zeros(ND), Lam, mph=0.0)
    vals.append(r['scalar'][0].real); print(f"   Lam={Lam:4.0f}: scalar part = {vals[-1]:+.3e}")
assert all(abs(v) > 1e-6 for v in vals) and vals[2] / vals[0] > 50      # power-law growth (Lam^5 in this 8D toy; the 4D-like power is not the point)
# (D) two-loop chains, pointwise
k1, k2 = rng.normal(size=ND), rng.normal(size=ND); q = np.array([0.4, -0.2, 0.1, 0.7, 0, 0, 0, 0])
S = lambda x: np.linalg.inv(1j * sl(x))
worst = 0
for vl, vr in (vec, chi, alt):
    n = len(vl)
    rainbow = sum(vl[a] @ S(q + k1) @ vl[b] @ S(q + k1 + k2) @ vr[b] @ S(q + k1) @ vr[a] for a in range(n) for b in range(n))
    crossed = sum(vl[a] @ S(q + k1) @ vl[b] @ S(q + k1 + k2) @ vr[a] @ S(q + k2) @ vr[b] for a in range(n) for b in range(n))
    for X in (rainbow, crossed):
        worst = max(worst, abs(np.trace(X)), abs(np.trace(g5 @ X))); assert np.allclose(Gchi @ X @ Gchi, -X)
print(f"(D) two-loop rainbow/crossed integrands: max |tr|, |tr g5| = {worst:.1e}; Gchi X Gchi = -X")
print("ALL CHECKS PASSED")
