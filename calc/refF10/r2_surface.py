"""refF10 / r2: is the level-summed 'surface constant' of the fixed-K fermion bubble really zero?  (Track F8 Remark (ii)).

Object: at fixed internal photon momentum K = (k, khat) the gamma5-even EE bubble with the l.q numerator,
     L(l) = 8 l.q sum_{N,M} w_NM / ((l^2 + 2wN)(q^2 + 2wM)) = 8 l.q int dtA dtB W(u,v) e^{-tA l^2 - tB q^2},  q = l - k,
W = W^EE_even (closed form, verified in r1).  Two zero-momentum insertions give int d^4l d_rho d_sigma L; by Gauss its
trace is the 4D surface term  S(Lambda) = 2 pi^2 Lambda^3 d<L>/dLambda  (<.> = 4D angular average at |l| = Lambda).
Per level pair S -> -4 pi^2 A = -32 pi^2 (A = 8): mass and k independent.  The worker claims the sum over the tower is 0.
Tests (momentum space, Lambda -> infinity, nothing assumed about the order of sums):
  (i)   full tower (proper time with W):   S(Lambda) -> 0 like Lambda^{2n} for n < 0; grows for n > 0.
  (ii)  smooth level regulator w_NM -> w_NM e^{-eps(N+M)}:   S(Lambda -> inf; eps) = -32 pi^2 W(e^-eps, e^-eps) -> 0 as eps -> 0.
  (iii) hard truncation N, M <= L:   S(Lambda -> inf) = -32 pi^2 sum_kept w  (a two-loop photon mass for a finite tower).
Angular average: <e^{z cos}>_4D = 2 I1(z)/z, <cos e^{z cos}> = 2 I2(z)/z.
"""
import sys
import numpy as np
from scipy.special import ive

ok = True
AA = {'EE': 8.0, 'cc': -4.0}
w = 1.0; kk = 0.7; lam = 1.0

CH = {'ch': 'EE'}
def Wfull(n, eps=0.0):
    def f(tA, tB):
        lu = -2 * w * tA - eps; lv = -2 * w * tB - eps
        u = np.exp(lu); v = np.exp(lv)
        omuv = -np.expm1(lu + lv)
        g = - lam * np.expm1(lu) * np.expm1(lv) / omuv
        if CH['ch'] == 'EE':
            return np.exp(n * (np.log1p(u * v) - np.log(omuv)) + g)
        return -n * (u + v) * np.exp((n - 1) * np.log1p(u * v) - n * np.log(omuv) + g)
    return f

def avg_terms(L, tA, tB):
    """<l.q e^{-tA l^2 - tB q^2}> and its Lambda-derivative, |l| = L, |k| = kk."""
    z = 2 * tB * L * kk
    zs = np.where(z < 1e-8, 1e-8, z)
    pre = np.exp(-tA * L**2 - tB * (L - kk)**2)           # e^{-tA L^2 - tB(L^2+k^2) + z}
    a1 = 2 * ive(1, zs) / zs; a2 = 2 * ive(2, zs) / zs
    # small-z limits
    a1 = np.where(z < 1e-8, 1.0, a1); a2 = np.where(z < 1e-8, 0.0 * z, a2)
    F = pre * (L**2 * a1 - L * kk * a2)
    return F

def S_of(Lam, Wf, ny=700):
    """S = 2 pi^2 L^3 d<L>/dL via a symmetric difference of <L>(Lambda); t = e^y / Lambda^2."""
    y = np.linspace(-28.0, 8.0, ny); hy = y[1] - y[0]
    def Lavg(L):
        t = np.exp(y) / Lam**2
        TA, TB = np.meshgrid(t, t, indexing='ij')
        J = TA * TB * hy * hy
        return AA[CH['ch']] * np.sum(J * Wf(TA, TB) * avg_terms(L, TA, TB))
    h = 1e-3 * Lam
    return 2 * np.pi**2 * Lam**3 * (Lavg(Lam + h) - Lavg(Lam - h)) / (2 * h)

def Wclosed(n, uu, vv):
    g = np.exp(-lam * (1 - uu) * (1 - vv) / (1 - uu * vv))
    if CH['ch'] == 'EE': return ((1 + uu * vv) / (1 - uu * vv))**n * g
    return -n * (uu + vv) * (1 + uu * vv)**(n - 1) / (1 - uu * vv)**n * g

for chan in ('EE', 'cc'):
    CH['ch'] = chan; P0 = -4 * np.pi**2 * AA[chan]
    print(f'==== channel {chan}: per-pair surface value P0 = {P0:+.4f}')
    print(f"fixed K: |k| = {kk}, lambda = khat^2/2w = {lam}, w = {w};  per-pair surface value P0 = {P0:.4f}")
    print("(i) full tower")
    for n in (-0.5, -0.25, 0.3):
        vals = []
        for Lam in (10.0, 100.0, 1e3, 1e4, 1e5):
            vals.append(S_of(Lam, Wfull(n)))
        print(f"  n={n:+.2f}: S(Lambda) = " + ", ".join(f"{v:+.5e}" for v in vals))
        rat = [vals[i + 1] / vals[i] for i in range(len(vals) - 1)]
        print(f"           ratios per decade = " + ", ".join(f"{r:.4f}" for r in rat) + f"   (expected 10^(2n) = {10**(2*n):.4f})")
        good = abs(rat[-1] - 10**(2 * n)) < 0.02 * 10**(2 * n); ok &= good
        print("           scaling", "PASS" if good else "FAIL")

    print("(ii) smooth level regulator e^{-eps(N+M)}, n = -0.5: S(Lambda large) vs P0 W(e^-eps,e^-eps)")
    n = -0.5
    for eps in (0.3, 0.1, 0.03, 0.01):
        Lam = 3e3 / eps
        s = S_of(Lam, Wfull(n, eps))
        ref = P0 * Wclosed(n, np.exp(-eps), np.exp(-eps))
        good = abs(s - ref) < 2e-3 * abs(ref) + 1e-6; ok &= good
        print(f"  eps={eps:5.2f}: S = {s:+.6f}   P0*W = {ref:+.6f}   S/P0 = {s/(P0):+.6f}  {'PASS' if good else 'FAIL'}")

    print("(iii) hard truncation N, M <= L (weights by FFT of the closed form), n = -0.5")
    M = 1024; r = 0.9
    th = 2 * np.pi * np.arange(M) / M; z = r * np.exp(1j * th)
    C = np.fft.fft2(Wclosed(n, z[:, None], z[None, :])) / M**2
    for Lt in (0, 3, 10, 30):
        idx = np.arange(Lt + 1)
        wNM = C[:Lt + 1, :Lt + 1].real * r ** (-(idx[:, None] + idx[None, :]))
        def Wtr(tA, tB, wNM=wNM, idx=idx):
            out = np.zeros_like(tA)
            for N in idx:
                uN = np.exp(-2 * w * N * tA)
                for Mm in idx:
                    out += wNM[N, Mm] * uN * np.exp(-2 * w * Mm * tB)
            return out
        Lam = 3e3 * max(1, Lt)
        s = S_of(Lam, Wtr, ny=500)
        ref = P0 * wNM.sum()
        good = abs(s - ref) < 2e-3 * abs(ref) + 1e-6; ok &= good
        print(f"  L={Lt:3d}: sum_kept w = {wNM.sum():+.6f};  S(Lambda={Lam:.0e}) = {s:+.5f}  vs P0*sum w = {ref:+.5f}  {'PASS' if good else 'FAIL'}")

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
