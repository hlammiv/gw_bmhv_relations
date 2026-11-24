"""SC2 / C6: independent second computation of the gauge part D~_G of the theory-B finite vertex remainder
   D~ = Lambda(kappa) - e^{-kappa^2/2} Lambda(0),  Lambda = Lambda_F - (1-xi) Lambda_G,  at n = 0.
Target: table of trackF_vertex.tex Sec. 4.2 (calc/trackF3/c3_vertex_khat.py), units i e^2 (4pi)^(-2-n/2),
structures [gamma^mu, p^mu pslash, p^mu p'slash, p'^mu pslash, p'^mu p'slash, p'slash gamma^mu pslash].

Method (different from trackF3, which evaluated the full three-vertex chain L.Gamma G Gamma G L.Gamma with a
coherent-state Wick engine and 10+ gauge structures):
  The gauge part of the photon propagator contracts the two loop vertices with L.  The tree Ward identity
     L.Gamma(L) G(p'-l) = D(p') E(lhat) G(p'-l) - E(lhat),   G(p-l) L.Gamma(-L) = -E(-lhat) + G(p-l) E(-lhat) D(p),
  and <0|D(p') = <0| i p'slash, D(p)|0> = i pslash |0>  (the supercharge annihilates the zero mode) reduce
     Lambda_G = (d) - (b) - (c) + (a):
     (d) i p'slash E G(p'-l) Gamma^mu(K_e) G(p-l) E^-1 i pslash   [two propagators],
     (b) i p'slash E G(p'-l) Gamma^mu E^-1,  (c) E Gamma^mu G(p-l) E^-1 i pslash   [one propagator],
     (a) E Gamma^mu E^-1 = Gamma^mu, whose transverse factor is exactly <0|E_e|0> = e^{-kappa^2/2}: drops out of D~.
  Transverse matrix elements are derived by normal ordering (one oscillator per direction), not by the Wick engine:
     W0 = <0|E(l)e^{-t2 H}E(k)e^{-t1 H}E(-l)|0> = exp[-(1-u1u2) l^2 + (u1-u2) l.k - k^2/2],
     <0|E(l) DD e^{-t2H} E(k) DD e^{-t1H} E(-l)|0> = 2 w u1 u2 l^2 W0   (single-DD terms vanish by fermion parity),
  checked numerically below with truncated oscillator matrices (n = 1).
  The lhat Gaussian is done in closed form; at n = 0 only the shift (mean) moment survives.
  The 4D gamma algebra: explicit 4x4 matrices, least-squares projection on the six structures.
All three pieces are separately UV and IR finite in D~ at n = 0, so n = 0 is set directly (no extrapolation).
"""
import numpy as np, sys
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm

ok = True
# ---------- (0) check of the transverse closed forms with explicit matrices, one dimension ----------
Nb = 60
a = np.diag(np.sqrt(np.arange(1, Nb)), 1); ad = a.T
X = a + ad
def Eop(lam): return expm(1j * lam * X)
def ev(t, w, shift=0): return np.diag(np.exp(-2 * w * t * (np.arange(Nb) + shift)))
w = 0.7; t1, t2 = 0.31, 0.53; lam, kap = 0.45, -0.8   # lam = lhat/sqrt(2w), kap = khat/sqrt(2w)
u1, u2 = np.exp(-2 * w * t1), np.exp(-2 * w * t2)
vac = np.zeros(Nb); vac[0] = 1
M0 = vac @ Eop(lam) @ ev(t2, w) @ Eop(kap) @ ev(t1, w) @ Eop(-lam) @ vac
W0 = np.exp(-(1 - u1 * u2) * lam**2 + (u1 - u2) * lam * kap - kap**2 / 2)
# DD = sqrt(2w)(psi^dag a + psi a^dag); one dimension: fermion 0/1; right DD -> psi^dag a, left DD -> psi a^dag, F=1 sector H = 2w(N+1)
M1 = 2 * w * (vac @ Eop(lam) @ ad @ ev(t2, w, shift=1) @ Eop(kap) @ a @ ev(t1, w) @ Eop(-lam) @ vac)
print("(0) transverse closed forms vs truncated matrices (n=1):  W0 %.3e,  DD..DD %.3e" %
      (abs(M0 - W0), abs(M1 - 2 * w * u1 * u2 * lam**2 * W0)))
ok &= abs(M0 - W0) < 1e-12 and abs(M1 - 2 * w * u1 * u2 * lam**2 * W0) < 1e-12

# ---------- 4D gamma algebra ----------
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
Z = np.zeros((2, 2)); E2 = np.eye(2)
GAM = [np.block([[Z, -1j * s], [1j * s, Z]]) for s in (sx, sy, sz)] + [np.block([[Z, E2], [E2, Z]])]
def sl(v): return sum(v[i] * GAM[i] for i in range(4))
def kin(p2, pp2, pdp):
    p = np.array([0, 0, 0, np.sqrt(p2)]); aa = pdp / np.sqrt(p2); bb = np.sqrt(pp2 - aa * aa)
    return p, np.array([0, bb * 0.6, bb * 0.8, aa])
def projector(p, pp):
    A, B = sl(p), sl(pp)
    basis = [[GAM[m], p[m] * A, p[m] * B, pp[m] * A, pp[m] * B, B @ GAM[m] @ A] for m in range(4)]
    Mb = np.array([np.concatenate([basis[m][k].ravel() for m in range(4)]) for k in range(6)]).T
    def proj(words):   # words: function mu -> 4x4 matrix
        v = np.concatenate([words(m).ravel() for m in range(4)])
        c, res, *_ = np.linalg.lstsq(Mb, v, rcond=None)
        assert np.linalg.norm(Mb @ c - v) < 1e-12 * (1 + np.linalg.norm(v))
        return c
    return proj

def dtilde_G(p2, pp2, pdp, w, kk, nq=48, panels=None):
    """D~_G(n=0) in units i e^2 (4pi)^-2; kk = kappa^2 = khat_e^2/(2w)."""
    p, pp = kin(p2, pp2, pdp); k2 = p2 + pp2 - 2 * pdp
    proj = projector(p, pp); A, B = sl(p), sl(pp)
    # basis coefficients of the fixed words
    cBAGAA = proj(lambda m: B @ A @ GAM[m] @ A @ A); cBAGBA = proj(lambda m: B @ A @ GAM[m] @ B @ A)
    cBBGAA = proj(lambda m: B @ B @ GAM[m] @ A @ A); cBBGBA = proj(lambda m: B @ B @ GAM[m] @ B @ A)
    cBGA = proj(lambda m: B @ GAM[m] @ A); cG = proj(lambda m: GAM[m])
    xg, wg = leggauss(nq)
    if panels is None: panels = np.arange(-32.0, 26.0, 1.0)
    # rho panels in v = ln rho
    hw = 0.5 * (panels[1] - panels[0])          # half panel width in v = ln rho
    V, WV = [], []
    for lo in panels:
        V.append(lo + hw * (xg + 1)); WV.append(hw * wg)
    V = np.concatenate(V); WV = np.concatenate(WV); R = np.exp(V)
    # simplex variables, mapped x -> x^2 type grading near endpoints (smooth integrands)
    xs = 0.5 * (xg + 1); ws = 0.5 * wg
    e0 = np.exp(-kk / 2)
    tot = np.zeros(6, complex)
    for lo in panels:
        Rp = np.exp(lo + hw * (xg + 1)); Wp = hw * wg
        # ----- (d): s = rho(1-x), t1 = rho x y, t2 = rho x (1-y); Jacobian rho^2 x; measure drho = rho dv
        Rr, Xx, Yy = np.meshgrid(Rp, xs, xs, indexing='ij')
        Wt = np.einsum('i,j,k->ijk', Wp, ws, ws) * Rr**3 * Xx
        s = Rr * (1 - Xx); t1 = Rr * Xx * Yy; t2 = Rr * Xx * (1 - Yy)
        al, be = t1 / Rr, t2 / Rr
        Delta = (s * t1 * p2 + s * t2 * pp2 + t1 * t2 * k2) / Rr
        e1, e2 = -np.expm1(-2 * w * t1), -np.expm1(-2 * w * t2)          # 1 - u_i
        U1, U2 = 1 - e1, 1 - e2
        d = e2 - e1                                                       # u1 - u2
        sig = s + (e1 + e2 - e1 * e2) / (2 * w)                           # s + (1 - u1 u2)/2w
        q = kk * d * d / (8 * w * sig)
        Xm = e0 * np.expm1(q)                                             # X(kappa) - e^{-kk/2} X(0)
        base = Wt * s * Rr**-2 * np.exp(-Delta)
        # M0 part:  p'slash P'slash gamma P slash pslash - p'slash gamma pslash / rho,  P' = -al p + (1-be) p',  P = (1-al) p - be p'
        cAA = -al * (1 - al); cAB = al * be; cBA = (1 - be) * (1 - al); cBB = -(1 - be) * be
        f = base * Xm
        tot += (np.sum(f * cAA) * cBAGAA + np.sum(f * cAB) * cBAGBA + np.sum(f * cBA) * cBBGAA + np.sum(f * cBB) * cBBGBA
                - np.sum(f / Rr) * cBGA)
        # M1 part (DD..DD): transverse factor X u1 u2 [n/(2 sigma) + d^2 kk/(8 w sigma^2)] at n = 0; 4D factor i^3 -> -1 (L units)
        X1 = e0 * np.exp(q) * U1 * U2 * kk * d * d / (8 * w * sig**2)
        tot += -np.sum(base * X1) * cBGA

    # ----- (b), (c): two proper times s = rho(1-x), t = rho x ; Jacobian rho  (drho = rho dv)
    Rr2, Xx2 = np.meshgrid(R, xs, indexing='ij')
    W2 = np.einsum('i,j->ij', WV, ws) * Rr2**2
    s2 = Rr2 * (1 - Xx2); tt = Rr2 * Xx2
    et = -np.expm1(-2 * w * tt)
    sig2 = s2 + et / (2 * w)
    Xm2 = e0 * np.expm1(kk * et * et / (8 * w * sig2))
    for msq in (pp2, p2):      # (b) with p'^2, (c) with p^2;  each enters Lambda_G with -1 and gives -(s/rho) m^2 gamma^mu
        Dl = s2 * tt * msq / Rr2
        tot += -(np.sum(W2 * s2 * Rr2**-2 * np.exp(-Dl) * Xm2 * (s2 / Rr2) * msq)) * cG
    # Lambda_G = (d) - (b) - (c) + (a); all factors of i are explicit above, no further sign
    return tot

# reference: trackF_vertex.tex table, G rows
REF = {((1, 1.3, 0.8), 1, 1): [-0.045102, 0.000975, -0.003545, -0.003956, 0.000750, -0.003671],
       ((1, 1.3, 0.8), 5, 2): [-0.035713, 0.000105, -0.000549, -0.000644, 0.000081, -0.002381],
       ((1, 2, 0.3), 1, 0.5): [-0.028272, 0.000622, -0.001786, -0.002309, 0.000311, -0.001546],
       ((1, 2, 0.3), 0.3, 2): [-0.039752, 0.002557, -0.006721, -0.007543, 0.001278, -0.001554]}
print("\n(1) D~_G(n=0), six structures [g^mu, p^mu p/, p^mu p'/, p'^mu p/, p'^mu p'/, p'/ g^mu p/]")
for (kv, w_, kk), ref in REF.items():
    c = dtilde_G(*kv, w_, kk, nq=40)
    c2 = dtilde_G(*kv, w_, kk, nq=56, panels=np.arange(-40.0, 30.0, 0.75))
    ref = np.array(ref)
    print(f"  kin {kv} w={w_} kk={kk}")
    print("     this code :", ' '.join(f'{x:+.6f}' for x in c2.real), "  (grid change %.1e, max|Im| %.1e)" % (np.max(abs(c2 - c)), np.max(abs(c2.imag))))
    print("     trackF3   :", ' '.join(f'{x:+.6f}' for x in ref), "  max diff %.1e" % np.max(abs(c2.real - ref)))
    ok &= np.max(abs(c2.real - ref)) < 3e-6 * 1 + 2e-6
print("\n(2) small kappa^2 (kin 1, w = 1): D~_G(0)/kk gamma^mu coefficient; trackF_vertex: -0.0721, -0.0701 at kk = 0.02, 0.08")
for kk, r in ((0.02, -0.0721), (0.08, -0.0701)):
    c = dtilde_G(1, 1.3, 0.8, 1.0, kk, nq=40)
    print(f"   kk={kk}: {c[0].real/kk:+.5f}"); ok &= abs(c[0].real / kk - r) < 1e-4
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)
