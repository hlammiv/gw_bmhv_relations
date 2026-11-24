"""Referee FF, script 1: independent checks of Track F claim 1 (and a bubble spot check).
Method differs from the author's (Cartesian oscillator basis, rectangular first-order matrices): here the
second-order operators T^dag T and T T^dag are written out by hand from the form algebra and, separately,
from the gamma-matrix algebra, and diagonalized on a sinc-DVR grid (Colbert-Miller).  No spectrum input.
  [A first attempt with square first-order DVR matrices was discarded: spec(T^dag T) = spec(T T^dag) for any
   square matrix, so a square truncation always manufactures a spurious opposite-chirality zero mode.  The
   author's rectangular truncation avoids this; the second-order route used here avoids it too.]
 Forms (Witten):  (Q+Q^dag)^2 = -Lap + |grad W|^2 + sum_ab W_ab [psi_a^dag, psi_b]
     n=1: R (0-form) -d^2 + W'^2 - W'' ;  L (1-form) -d^2 + W'^2 + W''
     n=2: R = 0-form (+) 2-form: -Lap + |grad W|^2 -/+ Lap W ;  L = 1-forms: -Lap + |grad W|^2 + (2 W_ab - delta_ab Lap W)
 Gamma hedgehog n=2, T = sigma.d + (W_x + i s sigma3 W_y)  (first-order terms cancel since sigma^a M = M^dag sigma^a):
     T^dag T = -Lap + |grad W|^2 - [sigma1 (W_xx - s W_yy) + sigma2 (1+s) W_xy]
     T T^dag = -Lap + |grad W|^2 + [sigma1 (W_xx + s W_yy) + sigma2 (1-s) W_xy]
 A. n=1,2: forms vs gamma-matrix hedgehog, harmonic and anharmonic; species count at n=1.
 B. g_k(n) = sum_{a+b=k} C(n+a-1,a) C(n,b) vs Taylor coefficients of coth^n, symbolic in n; R/L split; n<0; asymptotics.
 C. heat-kernel identity for real n from the O(n)-sector decomposition of 0-forms (symbolic series identity).
 D. bubble n=2 spot check (T^dag T = -Lap + m^2 - sigma.grad m, T T^dag = -Lap + m^2 + sigma.grad m).
"""
import numpy as np, sympy as sp, sys
ok = True
def dvr2(N, h):
    i = np.arange(N); d = i[:, None] - i[None, :]
    with np.errstate(divide='ignore'):
        K = np.where(d == 0, np.pi**2 / (3 * h * h), 2.0 * (-1.0) ** d / (h * h * d**2 + (d == 0)))
    return (i - (N - 1) / 2) * h, K          # K = -d^2/dx^2
ev = lambda H, k: np.linalg.eigvalsh(H)[:k]
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0])

print("A. brute force, sinc-DVR, second-order operators")
for lam in (0.0, 0.15):
    x, K = dvr2(260, 0.07); Wp = x + lam * x**3; Wpp = 1 + 3 * lam * x**2
    eR = ev(K + np.diag(Wp**2 - Wpp), 6); eL = ev(K + np.diag(Wp**2 + Wpp), 6)
    print(f" n=1 lam={lam}: R {np.round(eR,6)}\n              L {np.round(eL,6)}")
    if lam == 0:
        good = np.allclose(eR, 2*np.arange(6), atol=1e-7) and np.allclose(eL, 2*np.arange(1, 7), atol=1e-7)
    else:
        good = abs(eR[0]) < 1e-8 and np.allclose(eR[1:], eL[:5], atol=1e-7) and abs(eR[1] - 2.341939) < 1e-6
    ok &= good
    print("   -> R: one zero mode then levels of multiplicity 1; L: the same levels without the zero mode:"
          " one Dirac fermion per level, ONE Kaplan wall fermion.", 'OK' if good else 'FAIL', f" gap {eR[1]:.6f}")
    N, h = 46, 0.22
    x, K1 = dvr2(N, h); I = np.eye(N)
    Lap = np.kron(K1, I) + np.kron(I, K1)
    X = np.kron(x, np.ones(N)); Y = np.kron(np.ones(N), x); r2 = X**2 + Y**2; f = 1 + lam * r2
    gW2 = f**2 * r2; Wxx = f + 2*lam*X**2; Wyy = f + 2*lam*Y**2; Wxy = 2*lam*X*Y; LW = Wxx + Wyy
    H0 = Lap + np.diag(gW2)
    eR = np.sort(np.concatenate([ev(H0 - np.diag(LW), 30), ev(H0 + np.diag(LW), 30)]))[:16]
    Z = np.zeros_like(H0)
    def blk(a11, a12, a22): return np.block([[H0 + np.diag(a11), np.diag(a12)], [np.diag(a12).conj().T, H0 + np.diag(a22)]])
    eL = ev(blk(Wxx - Wyy, 2*Wxy, Wyy - Wxx), 16)
    res = {}
    for s in (+1, -1):
        # potential matrices in the sigma basis: sigma1 a + sigma2 b = [[0, a - i b],[a + i b, 0]]
        a, b = -(Wxx - s*Wyy), -(1 + s)*Wxy
        gR = ev(blk(0*a, a - 1j*b, 0*a).astype(complex), 16)
        a, b = (Wxx + s*Wyy), (1 - s)*Wxy
        gL = ev(blk(0*a, a - 1j*b, 0*a).astype(complex), 16)
        res[s] = (np.max(abs(gR-eR)) + np.max(abs(gL-eL)), np.max(abs(gR-eL)) + np.max(abs(gL-eR)))
    print(f" n=2 lam={lam}: forms R {np.round(eR[:9],5)}\n              forms L {np.round(eL[:9],5)}")
    print(f"   gamma hedgehog, orientation s: (dev from forms, dev from forms with R<->L):  s=+1 ({res[1][0]:.1e}, {res[1][1]:.1e});  s=-1 ({res[-1][0]:.1e}, {res[-1][1]:.1e})")
    good = res[-1][0] < 1e-7 and res[1][1] < 1e-7 and res[1][0] > 1 and abs(eR[0]) < 1e-7 and eL[0] > 1.9; ok &= good
    if lam == 0:
        mR = [int(np.sum(abs(eR-2*k) < 1e-4)) for k in range(4)]; mL = [int(np.sum(abs(eL-2*k) < 1e-4)) for k in range(4)]
        good2 = mR == [1, 2, 4, 6] and mL == [0, 2, 4, 6]; ok &= good2
        print(f"   max dev of the first 13 R levels from integers: {np.max(abs(eR[:13]-np.round(eR[:13]))):.1e}")
        print("   multiplicities at m^2=0,2,4,6: R", mR, "L", mL, 'OK' if good and good2 else 'FAIL')
    else:
        good2 = np.allclose(eR[1:13], eL[:12], atol=1e-7) and abs(eR[1] - 2.4417) < 1e-4; ok &= good2
        print(f"   zero mode {eR[0]:.1e}, gap {eR[1]:.5f}, pairing R\\0 = L: {'OK' if good and good2 else 'FAIL'}")
print(" components: n=1: 4D Weyl_R x 1 + Weyl_L x 1 = 4 = one 5D Dirac spinor.  n=2: 2+2 internal -> 8 = one 6D Dirac spinor.")
print(" n>=3: internal 2^(n-1) per chirality vs irreducible 2^floor(n/2): flavours =", [2**(n-1-n//2) for n in range(1, 9)], "for n=1..8")

print("\nB. degeneracies")
n, q = sp.symbols('n q')
def binom(top, k): return sp.prod([(top - i) for i in range(k)]) / sp.factorial(k)
ser = sp.series(sp.exp(n*sp.log((1+q)/(1-q))), q, 0, 8).removeO()
for k in range(8):
    gk = sp.expand(sum(binom(n + a - 1, a) * binom(n, k - a) for a in range(k + 1)))
    gR = sp.expand(sum(binom(n + a - 1, a) * binom(n, k - a) for a in range(k + 1) if (k - a) % 2 == 0))
    tk = sp.expand(ser.coeff(q, k))
    good = sp.simplify(gk - tk) == 0 and (k == 0 or sp.simplify(2*gR - gk) == 0) and (k == 0 or gk.subs(n, 0) == 0); ok &= bool(good)
    if k < 5: print(f"  k={k}: g_k = {sp.factor(gk)};  R part = {sp.factor(gR)};  g_k'(0) = {sp.diff(gk,n).subs(n,0)}  {'OK' if good else 'FAIL'}")
good = sp.expand(ser.coeff(q,1)-2*n)==0 and sp.expand(ser.coeff(q,2)-2*n**2)==0 and sp.expand(ser.coeff(q,3)-(4*n**3+2*n)/3)==0; ok&=bool(good)
print("  g_1=2n, g_2=2n^2, g_3=(4n^3+2n)/3:", 'OK' if good else 'FAIL', "; R/L split exactly half for k>=1 (k<8), symbolic in n")
def gseq(nv, K):
    g = np.zeros(K+1); g[0] = 1; g[1] = 2*nv
    for k in range(1, K): g[k+1] = (2*nv*g[k] + (k-1)*g[k-1])/(k+1)
    return g
for nv in (-0.3, -1.0, -1.7, 0.37, -2.0):
    g = gseq(nv, 4000); t = 0.21; qq = np.exp(-2*t)
    lhs = np.sum(g * qq**np.arange(4001)); rhs = (1/np.tanh(t))**nv
    good = abs(lhs-rhs) < 1e-10; ok &= good
    print(f"  n={nv:+.2f}: sum_k g_k q^k = {lhs:.10f}  coth^n = {rhs:.10f}  g_1..5 = {np.round(g[1:6],4)} {'OK' if good else 'FAIL'}")
print("  n=-1: g_k = 2(-1)^k exactly -> tower = alternating-sign (Pauli-Villars statistics) Dirac fermions, m_k^2 = 2 w k.")
from math import gamma
for nv in (-0.5, -1.5):
    g = gseq(nv, 20001); k = 20000
    asym = (-1)**k * k**(-nv-1) * 2**(-nv) / gamma(-nv) + k**(nv-1) * 2**nv / gamma(nv)
    print(f"  n={nv}: g_20000 = {g[k]:.6e}, asymptotic (-1)^k k^(-n-1) 2^(-n)/Gamma(-n) + k^(n-1) 2^n/Gamma(n) = {asym:.6e}")
print("  => for n<0 the weights alternate and decay like k^(|n|-1) (grow for n<-1): level sums are conditionally convergent")
print("     for -1<n<0 and need Abel summation for n<-1.")

print("\nC. sector sum for 0-forms at symbolic n:  sum_l h_l(n) q^l /(1-q^2) = (1-q)^(-n)")
def h(l): return binom(l + n - 1, l) - (binom(l + n - 3, l - 2) if l >= 2 else 0)
lhs = sp.series(sum(h(l) * q**l for l in range(10)) / (1 - q**2), q, 0, 10).removeO()
rhs = sp.series(sp.exp(-n*sp.log(1-q)), q, 0, 10).removeO()
good = sp.simplify(sp.expand(lhs - rhs)) == 0; ok &= bool(good)
print("   identity through q^9, polynomial in n (hence all real n incl. negative):", 'OK' if good else 'FAIL')
print("   h_l(0) =", [h(l).subs(n, 0) for l in range(6)], "  (l=0 and l=2 cancel except for one state)")
print("   non-uniformity: coth^n(wt)-1 at n=-0.01 for wt = 1, 1e-2, 1e-10, 1e-100:",
      [float(f"{(1/np.tanh(t))**(-0.01)-1:.4f}") if t > 1e-50 else float(f'{(1e100)**(-0.01)-1:.4f}') for t in (1, 1e-2, 1e-10, 1e-100)])

print("\nD. bubble n=2, m = r^2-4")
N, h_ = 48, 0.17
x, K1 = dvr2(N, h_); I = np.eye(N); Lap = np.kron(K1, I) + np.kron(I, K1)
X = np.kron(x, np.ones(N)); Y = np.kron(np.ones(N), x); m = X**2 + Y**2 - 4
H0 = Lap + np.diag(m**2); off = np.diag(2*X - 1j*2*Y)          # sigma.grad m = [[0, m_x - i m_y],[m_x + i m_y, 0]]
a = np.sqrt(np.abs(ev(np.block([[H0, -off], [-off.conj().T, H0]]), 6))); b = np.sqrt(np.abs(ev(np.block([[H0, off], [off.conj().T, H0]]), 6)))
good = abs(a[0]-0.2640) < 2e-3 and np.max(abs(a-b)) < 1e-8 and a[0] > 0.2; ok &= good
print("   lowest masses", np.round(a, 4), " max|R-L| =", f"{np.max(abs(a-b)):.1e}", " no zero mode, vector-like:", 'OK' if good else 'FAIL')
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)
