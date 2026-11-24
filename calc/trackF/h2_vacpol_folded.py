"""H2: effective 4D vacuum polarisation seen by the zero mode in the bulk-photon theory (gamma5-even part), n real.

Exchange between two zero modes with one fermion-loop insertion, Feynman gauge (K_M Pi^{MN}=0 removes the xi terms):
   M^{mu nu}(k) = int_khat int_khat' F(khat) Pi^{mu nu}(k;khat,khat') F(khat') / ((k^2+khat^2)(k^2+khat'^2)),  F = exp(-khat^2/4w)
                = -2 e^2 (4 pi)^(-2-n) [ delta^{mu nu} m1 + k^mu k^nu m2 ],          (units k^2 = 1)
   m1 = int ds1 ds2 e^{-S} int dx int dT/T e^{-T M2} W (n xi - 2 M2),   m2 = int ... W * 2x(1-x),   M2 = x(1-x), S = s1+s2,
   W  = coth^n(wT) Delta^(-n/2),  Delta = a1 a2 - b^2,  a_i = s_i + (1+coth wT)/(4w),  b = cosh(w(t1-t2))/(4w sinh wT),
   xi = (b/4Delta) [ (2x-1) sinh(w(t1-t2))/sinh(wT) - cosh(w(t1-t2))/cosh(wT) ]      (= [T1/T0 averaged + d ln W/dT]/n ).
Reference (bulk-local structure, closed form at every n):
   W_ref = 2^n T^(-n/2) (S+1/2w)^(-n/2),  xi_ref = -x(1-x)/(S+1/2w)
   m1_ref = -2 2^n Gamma(-n/2) B(2+n/2,2+n/2) Dt(n),   Dt = int ds e^{-s} (s+1/2w)^(-n/2)      [= DR vacuum polarisation x tree exchange]
   m2_ref = +2 2^n Gamma(-n/2) B(2+n/2,2+n/2) D2(n),   D2 = int ds s e^{-s} (s+1/2w)^(-n/2)
Claims tested:
 1. xi closed form against its definition (finite difference of ln W plus the averaged T1/T0 from the Gaussian moments).
 2. limits: (i) no defect, w->0, khat'-integrated kernel -> ordinary DR in d=4+n: weight 2^n (4 pi T)^(-n/2) e^{-x(1-x)T khat^2}
            and <T1/T0> -> n/(2T) - x(1-x) khat^2;  (ii) khat=khat'=0: T1/T0 = -d ln coth^n/dT (4D gauge field, first referee).
 3. THE TEST: d1(n) = m1 - m1_ref and d2(n) = m2 - m2_ref are O(n): they vanish at n=0 from both sides.  Hence at O(n^0)
       M^{mu nu} = [pole x bulk-local F^2 insertion] + (k^2 delta - k k)/k^4 x pure log,  no w-dependent finite term.
 4. raw evaluation of m1 at n=-0.6 (no subtraction) against m1_ref + d1; second quadrature route.
 5. order of limits: at fixed n=-0.5, m1 grows like -(1/3) Gamma(1-n/2)^2 ln w for w -> infinity (w is the cutoff of the closed loop).
"""
import sys
import numpy as np
from scipy.special import gamma as G, beta as Bt, roots_laguerre, roots_legendre
from scipy.integrate import quad

def pieces(n, w, s1, s2, x, T, wa=None, wb=None):
    """returns (W, xi, Wref, xiref) on broadcast arrays.  w: profile of the fermion in the loop;
    wa, wb: profiles of the two external zero modes (default: same species)."""
    wa = w if wa is None else wa; wb = w if wb is None else wb
    t1 = x * T; t2 = (1 - x) * T
    u1 = np.exp(-2 * w * t1); u2 = np.exp(-2 * w * t2); q = u1 * u2
    omq = -np.expm1(-2 * w * T)
    b = (u1 + u2) / (4 * w * omq)
    cross = np.expm1(-2 * w * t1) * np.expm1(-2 * w * t2) / omq          # (1-u1)(1-u2)/(1-q)
    e1 = s1 + 1 / (4 * wa) + cross / (4 * w); e2 = s2 + 1 / (4 * wb) + cross / (4 * w)
    Delta = e1 * e2 + b * (e1 + e2)
    lnW = n * (np.log1p(q) - np.log(omq)) - 0.5 * n * np.log(Delta)
    dif = (np.expm1(-2 * w * t2) - np.expm1(-2 * w * t1)) / omq                 # (u2-u1)/(1-q), stable at small T
    xi = b / (4 * Delta) * ((2 * x - 1) * dif - (u1 + u2) / (1 + q))
    S = s1 + s2
    A = 1 / (4 * wa) + 1 / (4 * wb)
    lnWref = n * np.log(2.0) - 0.5 * n * np.log(T) - 0.5 * n * np.log(S + A)
    xiref = -x * (1 - x) / (S + A)
    return np.exp(lnWref) * np.exp(lnW - lnWref), xi, np.exp(lnWref), xiref

def grids(NL=28, NX=64, umin=-40.0, umax=13.0, h=0.125):
    sl, wl = roots_laguerre(NL)
    xg, wx = roots_legendre(NX); xg = 0.5 * (xg + 1); wx = 0.5 * wx
    u = np.arange(umin, umax + h / 2, h); Tg = np.exp(u)
    return sl, wl, xg, wx, Tg, h

def integrate(n, w, mode, gr=None, wa=None, wb=None):
    """mode 'diff': (m1-m1_ref, m2-m2_ref);  mode 'raw': (m1, m2) directly (n<0 only)."""
    sl, wl, xg, wx, Tg, h = gr or grids()
    X = xg[:, None]; T = Tg[None, :]; M2 = X * (1 - X); eT = np.exp(-T * M2)
    r1 = r2 = 0.0
    for i, s1 in enumerate(sl):
        for j, s2 in enumerate(sl):
            W, xi, Wr, xir = pieces(n, w, s1, s2, X, T, wa, wb)
            if mode == 'diff':
                f1 = eT * (W * (n * xi - 2 * M2) - Wr * (n * xir - 2 * M2)); f2 = eT * (W - Wr) * 2 * M2
            else:
                f1 = eT * W * (n * xi - 2 * M2); f2 = eT * W * 2 * M2
            r1 += wl[i] * wl[j] * np.sum(wx[:, None] * f1) * h; r2 += wl[i] * wl[j] * np.sum(wx[:, None] * f2) * h
    return r1, r2

def refs(n, w):
    Dt = quad(lambda s: np.exp(-s) * (s + 0.5 / w)**(-n / 2), 0, np.inf, epsrel=1e-12)[0]
    D2 = quad(lambda s: s * np.exp(-s) * (s + 0.5 / w)**(-n / 2), 0, np.inf, epsrel=1e-12)[0]
    pre = 2 * 2.0**n * G(-n / 2) * Bt(2 + n / 2, 2 + n / 2)
    return -pre * Dt, pre * D2

ok = True
rng = np.random.default_rng(5)
print("1. xi closed form vs definition  [ <T1/T0> + d ln W/dT ] / n")
dmax = 0
for _ in range(6):
    n = rng.uniform(-1, 1); w = rng.uniform(0.3, 3); s1, s2 = rng.uniform(0.1, 2, 2); x = rng.uniform(0.05, 0.95); T = rng.uniform(0.1, 3)
    def lnW(TT): 
        W = pieces(n, w, s1, s2, x, TT)[0]; return np.log(W)
    hh = 1e-4 * T; dln = (lnW(T + hh) - lnW(T - hh)) / (2 * hh)
    t1 = x * T; t2 = (1 - x) * T; u1 = np.exp(-2 * w * t1); u2 = np.exp(-2 * w * t2); q = u1 * u2
    c = (1 + q) / (1 - q); b = (u1 + u2) / (4 * w * (1 - q)); a1 = s1 + (1 + c) / (4 * w); a2 = s2 + (1 + c) / (4 * w); Dl = a1 * a2 - b * b
    kk = n * b / (2 * Dl) / (2 * w); k2 = n * (a1 + a2) / (2 * Dl) / (2 * w)       # <kap.kap'>, <kap^2+kap'^2> (Gaussian moments)
    tau1 = (2 * w * q / (1 + q)) * (2 * n / (1 - q) + (2 * (u1 + u2) * kk - (1 + q) * k2) / (1 - q)**2)
    xi = pieces(n, w, s1, s2, x, T)[1]
    dmax = max(dmax, abs((tau1 + dln) / n - xi) / abs(tau1 / n))
good = dmax < 1e-6; ok &= good      # central difference of ln W: noise ~1e-7
print(f"   max relative deviation {dmax:.1e}  {'OK' if good else 'FAIL'};  small-T limit xi*(S+1/2w)/(-x(1-x)) =",
      f"{pieces(0.3, 1.0, 0.7, 0.4, 0.3, 1e-9)[1] * (1.1 + 0.5) / (-0.21):.8f}")

print("\n2. limits")
n, w, kh2, x, T = -0.7, 1e-4, 1.7, 0.3, 0.9
t1 = x * T; t2 = (1 - x) * T; u1 = np.exp(-2 * w * t1); u2 = np.exp(-2 * w * t2); q = u1 * u2
c = (1 + q) / (1 - q); d = (u1 + u2) / (1 - q)
Wk = c**n * (np.pi * c / w)**(-n / 2) * np.exp(-kh2 * (c * c - d * d) / (4 * w * c))
kkp = (d / c) * kh2; kp2 = (d / c)**2 * kh2 + 2 * w * n / c
tau = (2 * w * q / (1 + q)) * (2 * n / (1 - q) + (2 * (u1 + u2) * kkp - (1 + q) * (kh2 + kp2)) / (2 * w * (1 - q)**2))
dr_w = 2.0**n * (4 * np.pi * T)**(-n / 2) * np.exp(-x * (1 - x) * T * kh2); dr_t = n / (2 * T) - x * (1 - x) * kh2
good = abs(Wk / dr_w - 1) < 1e-6 and abs(tau / dr_t - 1) < 1e-6; ok &= good
print(f"   (i) w=1e-4: weight/DR = {Wk/dr_w:.8f},  <T1/T0>/(n/2T - x(1-x)khat^2) = {tau/dr_t:.8f}  {'OK' if good else 'FAIL'}")
w = 1.3; T = 0.8; q = np.exp(-2 * w * T); hh = 1e-6
lhs = 4 * n * w * q / (1 - q * q); rhs = -(n * np.log(1 / np.tanh(w * (T + hh))) - n * np.log(1 / np.tanh(w * (T - hh)))) / (2 * hh)
good = abs(lhs / rhs - 1) < 1e-7; ok &= good
print(f"   (ii) khat=khat'=0: T1/T0 = {lhs:.8f},  -d ln coth^n/dT = {rhs:.8f}  {'OK' if good else 'FAIL'}")

print("\n3. THE TEST:  d1 = m1 - m1_ref,  d2 = m2 - m2_ref  as functions of n  (k^2 = 1)")
gr = grids()
res = {}
for w in (0.3, 1.0, 5.0):
    print(f"   w/k^2 = {w}")
    for n in (-0.4, -0.2, -0.1, -0.05, 0.05, 0.1, 0.2):
        d1, d2 = integrate(n, w, 'diff', gr); res[(w, n)] = (d1, d2)
        print(f"      n={n:+.2f}:  d1 = {d1:+.6f}  d1/n = {d1/n:+.6f}    d2 = {d2:+.6f}  d2/n = {d2/n:+.6f}")
    # both one-sided limits of d/n must agree (=> d(0)=0, d = O(n)); intercept of a linear fit of d vs n through n=+-0.05,+-0.1
    for comp, name in ((0, 'd1'), (1, 'd2')):
        lo = 2 * res[(w, -0.05)][comp] / -0.05 - res[(w, -0.1)][comp] / -0.1
        hi = 2 * res[(w, 0.05)][comp] / 0.05 - res[(w, 0.1)][comp] / 0.1
        good = abs(lo - hi) < 3e-3 * max(1, abs(lo)); ok &= good
        print(f"      {name}/n extrapolated to 0 from n<0: {lo:+.5f}, from n>0: {hi:+.5f}  ->  {name} = O(n)  {'OK' if good else 'FAIL'}")

print("   species: external zero modes with w_a=0.5, w_b=3, loop fermion w=1.2 (reference uses S + 1/4w_a + 1/4w_b: the tree exchange a-b)")
sp = {n: integrate(n, 1.2, 'diff', gr, 0.5, 3.0) for n in (-0.1, -0.05, 0.05, 0.1)}
for comp, name in ((0, 'd1'), (1, 'd2')):
    lo = 2 * sp[-0.05][comp] / -0.05 - sp[-0.1][comp] / -0.1; hi = 2 * sp[0.05][comp] / 0.05 - sp[0.1][comp] / 0.1
    good = abs(lo - hi) < 3e-3 * max(1, abs(lo)); ok &= good
    print(f"      {name}/n -> {lo:+.5f} (n<0), {hi:+.5f} (n>0)  ->  pole multiplies the a-b tree exchange, universal dZ3  {'OK' if good else 'FAIL'}")

print("\n4. raw m1, m2 at n=-0.6 (no subtraction, long T grid) vs  ref + d;  and a second quadrature route")
grl = grids(umin=-110.0)
for w in (1.0,):
    n = -0.6
    r1, r2 = integrate(n, w, 'raw', grl); d1, d2 = integrate(n, w, 'diff', gr); m1r, m2r = refs(n, w)
    good = abs(r1 / (m1r + d1) - 1) < 1e-6 and abs(r2 / (m2r + d2) - 1) < 1e-6; ok &= good
    print(f"   w={w}: m1 raw {r1:.8f}  ref+d1 {m1r+d1:.8f} (ref {m1r:.6f});  m2 raw {r2:.8f}  ref+d2 {m2r+d2:.8f}  {'OK' if good else 'FAIL'}")
    # route B: trapezoid in ln s1, ln s2 (instead of Gauss-Laguerre), midpoint-type sinh map in x, coarser T grid
    sg = np.exp(np.arange(-24, 4.01, 0.4)); ws = sg * np.exp(-sg) * 0.4
    v = np.arange(-14, 14.01, 0.35); xg = 1 / (1 + np.exp(-v)); wx = xg * (1 - xg) * 0.35
    u = np.arange(-40, 13.01, 0.25); Tg = np.exp(u)
    X = xg[:, None]; T = Tg[None, :]; M2 = X * (1 - X); eT = np.exp(-T * M2); acc = 0.0
    for i, s1 in enumerate(sg):
        for j, s2 in enumerate(sg[: i + 1]):
            W, xi, Wr, xir = pieces(n, w, s1, s2, X, T)
            f = eT * (W * (n * xi - 2 * M2) - Wr * (n * xir - 2 * M2))
            if j < i:   # use s1<->s2 with x<->1-x symmetry
                W, xi, Wr, xir = pieces(n, w, s2, s1, X, T); f = f + eT * (W * (n * xi - 2 * M2) - Wr * (n * xir - 2 * M2))
            acc += ws[i] * ws[j] * np.sum(wx[:, None] * f) * 0.25
    good = abs(acc / d1 - 1) < 2e-4; ok &= good
    print(f"   d1(n=-0.6,w=1): route A {d1:.7f}   route B {acc:.7f}  {'OK' if good else 'FAIL'}")

print("\n5. w -> infinity at fixed n = -0.5:  m1(w) and its slope in ln w  vs  -(1/3) Gamma(1-n/2)^2 = %.5f" % (-G(1.25)**2 / 3))
n = -0.5; prev = None; sl_ = []
grw = grids(NL=40, umin=-110.0, umax=13.0)
for w in (10.0, 100.0, 1000.0, 1e4):
    r1, _ = integrate(n, w, 'raw', grw)
    if prev is not None: sl_.append((r1 - prev) / np.log(10.0))
    print(f"   w={w:8.0f}:  m1 = {r1:+.6f}" + (f"   slope {sl_[-1]:+.5f}" if sl_ else ""))
    prev = r1
good = abs(sl_[-1] / (-G(1.25)**2 / 3) - 1) < 0.03; ok &= good
print("   no finite limit: the closed loop is cut off by w;  slope ->", 'OK' if good else 'FAIL')
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
