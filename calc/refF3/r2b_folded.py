"""R2b (referee 3): the folded exchange m1, m2 of trackF.tex eq. (m1) and Prop. (vp), evaluated independently.
   M^{mu nu} = -2 e^2 (4 pi)^(-2-n) [ delta m1 + k k m2 ],  units k^2 = 1,  w = omega/k^2.
Quadrature differs from calc/trackF/h2 (trapezoid in ln s1, ln s2, ln T; tanh-sinh in x).
Sections (select with argv):  A boundary term / continuation;  B d_i(n) two-sided, exact slope at n=0, fit;
   C remainder after subtracting the claimed pole term;  D large-w behaviour of the O(n) remainder;
   E w -> infinity at fixed n;  F species.
"""
import sys, numpy as np
from scipy.special import gamma as G, beta as Bt, exp1
from scipy.integrate import quad
import fold
EG = 0.5772156649015329
which = (sys.argv[1] if len(sys.argv) > 1 else "ABCDEF") if __name__ == "__main__" else ""

def refs(n, w, A=None):
    A = 1/(2*w) if A is None else A
    Dt = quad(lambda s: np.exp(-s)*(s+A)**(-n/2), 0, np.inf, epsabs=0, epsrel=1e-13, limit=400)[0]
    D2 = quad(lambda s: s*np.exp(-s)*(s+A)**(-n/2), 0, np.inf, epsabs=0, epsrel=1e-13, limit=400)[0]
    pre = 2*2.0**n*G(-n/2)*Bt(2+n/2, 2+n/2)
    return -pre*Dt, pre*D2, Dt, D2

def mk(kind, n, w, wa=None, wb=None):
    wa_ = w if wa is None else wa; wb_ = w if wb is None else wb; A = 1/(4*wa_)+1/(4*wb_)
    def fn(s1, s2, x, T, M2):
        g = fold.geom(w, s1, s2, x, T, wa_, wb_)
        dl = fold.lw_minus_ref(w, s1, s2, x, T, wa_, wb_, g)
        S = s1+s2; eT = np.exp(-T*M2)
        xi = fold.xi_closed(w, x, g); xir = -M2/(S+A)
        if kind == 'slope':                       # d/dn at n=0 of the 'diff' integrands
            return eT*((xi-xir) - 2*M2*dl), eT*2*M2*dl
        lWr = n*np.log(2.0) - 0.5*n*np.log(T) - 0.5*n*np.log(S+A)
        Wr = np.exp(lWr); W = np.exp(lWr + n*dl)
        if kind == 'diff':
            return eT*(W*(n*xi-2*M2) - Wr*(n*xir-2*M2)), eT*(W-Wr)*2*M2
        if kind == 'bp':
            return eT*W*(n*xi-2*M2), eT*W*2*M2
        if kind == 'raw':                         # before the integration by parts
            return eT*W*(1/T + n*fold.tau_over_n(w, g) - M2), eT*W*2*M2
        if kind == 'smallT':                      # diagnostics: (xi-xi_ref)/T, dl/T
            return (xi-xir)/T, dl/T
    return fn

def run(kind, n, w, wa=None, wb=None, **kw):
    sc = [w, w if wa is None else wa, w if wb is None else wb]
    gr = fold.grids(sc, **kw)
    return np.array(integrate_(mk(kind, n, w, wa, wb), w, gr))
integrate_ = fold.integrate

ok = True
if 'A' in which:
    print("A. Boundary term and continuation (w = 1).  raw = integrand before integration by parts, convergent only for n < -2;")
    print("   bp = eq. (m1), convergent for all n < 0.  Claim: raw = bp for n < -2 (so bp IS the analytic continuation).")
    for n in (-3.0, -2.5):
        raw = run('raw', n, 1.0, uT=(-75/abs(1+n/2), 13.0))[0]; bp = run('bp', n, 1.0, uT=(-75/abs(n/2), 13.0))[0]
        good = abs(raw/bp-1) < 1e-7; ok &= good
        print(f"   n={n}:  raw {raw:+.9f}   bp {bp:+.9f}   rel diff {raw/bp-1:+.1e}  {'OK' if good else 'FAIL'}")
    n = -2.0
    raw = run('raw', n, 1.0, uT=(-45.0, 13.0))[0]; bp = run('bp', n, 1.0, uT=(-75.0, 13.0))[0]
    bnd = (2 + 0.5)/4                                       # int ds1 ds2 e^{-S} (S+1/2w)/4  = D2tilde(n=-2)/4
    good = abs((raw-bp)/bnd-1) < 1e-6; ok &= good
    print(f"   n=-2:   raw - bp = {raw-bp:+.9f};  boundary term (1/4) Dtilde_2(n=-2) = (2 + 1/2w)/4 = {bnd:.9f}  {'OK' if good else 'FAIL'}")
    print("   => at n=-2 (two bulk dimensions) the dropped term is finite: a delta^{mu nu} x bulk-mass insertion Dtilde_2 with w-independent")
    print("      coefficient (Schwinger-type), not a mass ~ w.  For -2<n<0 it is a pure power T^(-1-n/2) with no finite part.")

if 'B' in which:
    print("\nB. d_i(n) = m_i - m_i^ref, two-sided, down to |n| = 0.002; exact slope d_i'(0) from the n-derivative of the integrand at n = 0")
    ns = [-0.4, -0.2, -0.1, -0.05, -0.02, -0.01, -0.005, -0.002, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2]
    for w in (0.3, 1.0, 5.0):
        sl = run('slope', 0, w)
        ds = np.array([run('diff', n, w) for n in ns])
        print(f"   w = {w}:  exact d1'(0) = {sl[0]:+.7f}   d2'(0) = {sl[1]:+.7f}")
        print("      n      d1/n        d2/n")
        for n, d in zip(ns, ds): print(f"   {n:+.3f}  {d[0]/n:+.7f}  {d[1]/n:+.7f}")
        for c, nm in ((0, 'd1'), (1, 'd2')):
            p = np.polyfit(ns, ds[:, c], 5)                 # free constant term
            good = abs(p[-1]) < 2e-7 and abs(p[-2]/sl[c]-1) < 2e-4; ok &= good
            print(f"      degree-5 fit of {nm}(n), free intercept:  {nm}(0) = {p[-1]:+.2e},  slope {p[-2]:+.7f} (exact {sl[c]:+.7f}),  curvature {p[-3]:+.5f}  {'OK' if good else 'FAIL'}")
    # grid convergence
    a = run('diff', -0.05, 1.0); b = run('diff', -0.05, 1.0, hs=0.3, hT=0.15, nx=61)
    print(f"   grid check (n=-0.05, w=1): d1 {a[0]:+.10f} vs finer {b[0]:+.10f};  d2 {a[1]:+.10f} vs {b[1]:+.10f}")
    # raw (unsubtracted) bp against ref + d
    for n in (-0.6, -0.3):
        bp = run('bp', n, 1.0, uT=(-75/abs(n/2), 13.0)); d = run('diff', n, 1.0); r = refs(n, 1.0)
        good = abs(bp[0]/(r[0]+d[0])-1) < 1e-6 and abs(bp[1]/(r[1]+d[1])-1) < 1e-6; ok &= good
        print(f"   unsubtracted n={n}, w=1: m1 {bp[0]:+.8f} vs ref+d1 {r[0]+d[0]:+.8f};  m2 {bp[1]:+.8f} vs ref+d2 {r[1]+d[1]:+.8f}  {'OK' if good else 'FAIL'}")
    # small-T rate of the subtracted integrand (needed for dominated convergence): (xi-xi_ref) and (lnW-lnW_ref)/n are O(T)
    for T in (1e-2, 1e-4, 1e-6):
        g = fold.geom(1.3, 0.4, 0.9, 0.3, T); A = 1/(2*1.3)
        print(f"   small T={T:.0e}: (xi-xi_ref)/T = {(fold.xi_closed(1.3, 0.3, g)+0.21/(1.3+A))/T:+.6f},  (lnW-lnW_ref)/(nT) = {fold.lw_minus_ref(1.3, 0.4, 0.9, 0.3, T)/T:+.6f}")

if 'C' in which:
    print("\nC. Remainder after subtracting the claimed pole term  (e^2/24pi^2)(-2/n)[delta Dt - kk D2]  (in m-normalisation: +2Dt/3n, -2D2/3n)")
    L = -EG + np.log(4*np.pi**2) + 5/3
    print(f"   claim at n -> 0:  r1 -> -(1/3)[5/3 - gamma_E + ln 4pi^2] = {-L/3:+.7f},  r2 -> {L/3:+.7f},  r1 + r2 = 0 (4D transverse), no w dependence")
    for w in (0.1, 0.3, 1.0, 5.0, 30.0):
        rows = []
        for n in (-0.02, -0.01, 0.01, 0.02):
            d = run('diff', n, w); m1r, m2r, Dt, D2 = refs(n, w)
            r1 = (4*np.pi)**(-n)*(m1r+d[0]) - 2*Dt/(3*n); r2 = (4*np.pi)**(-n)*(m2r+d[1]) + 2*D2/(3*n)
            rows.append((n, r1, r2))
        rows = np.array(rows)
        # symmetric 4-point extrapolation to n = 0 (cubic)
        p1 = np.polyfit(rows[:, 0], rows[:, 1], 3)[-1]; p2 = np.polyfit(rows[:, 0], rows[:, 2], 3)[-1]
        good = abs(p1 + L/3) < 2e-5 and abs(p2 - L/3) < 2e-5; ok &= good
        print(f"   w={w:5.1f}: r1(0) = {p1:+.7f}  r2(0) = {p2:+.7f}  r1+r2 = {p1+p2:+.1e};  at n=-0.01: non-transverse part r1+r2 = {rows[1,1]+rows[1,2]:+.5f} (O(n))  {'OK' if good else 'FAIL'}")
    print("   a delta^{mu nu} w term (photon mass) would show as r1(0) growing linearly with w, r2(0) fixed: absent.")

if 'D' in which:
    print("\nD. Large-w (= low-momentum, k^2 << omega) behaviour of the exact O(n) coefficients d_i'(0)")
    prev = None
    for w in (1.0, 10.0, 100.0, 1e3, 1e4, 1e5):
        sl = run('slope', 0, w); lw_ = np.log(w)
        s = "" if prev is None else f"   increments per e-fold: {(sl[0]-prev[0])/np.log(10):+.4f}, {(sl[1]-prev[1])/np.log(10):+.4f}"
        print(f"   w={w:8.0f}:  d1'(0) = {sl[0]:+.6f}   d2'(0) = {sl[1]:+.6f}   sum = {sl[0]+sl[1]:+.6f}" + s); prev = sl
    print("   (a photon-mass term at O(n) would be d1' ~ w; a polynomial in ln w is what a cutoff-like scale gives)")

if 'E' in which:
    print("\nE. w -> infinity at fixed n = -0.5: unsubtracted m1, m2 (author: m1 ~ -(1/3)Gamma(1-n/2)^2 ln w = %.5f ln w)" % (-G(1.25)**2/3))
    prev = None
    for w in (10.0, 1e2, 1e3, 1e4, 1e5, 1e6):
        bp = run('bp', -0.5, w, uT=(-150.0, 13.0))
        s = "" if prev is None else f"   slopes {(bp[0]-prev[0])/np.log(10):+.5f}, {(bp[1]-prev[1])/np.log(10):+.5f}"
        print(f"   w={w:9.0f}: m1 = {bp[0]:+.6f}  m2 = {bp[1]:+.6f}  m1+m2 = {bp[0]+bp[1]:+.6f}" + s); prev = bp

if 'F' in which:
    print("\nF. Species: external profiles w_a = 0.5, w_b = 3, loop w_l = 1.2 and w_l = 7 (reference: S + 1/4w_a + 1/4w_b)")
    for wl in (1.2, 7.0):
        sl = run('slope', 0, wl, 0.5, 3.0)
        ds = [run('diff', n, wl, 0.5, 3.0) for n in (-0.01, 0.01)]
        good = abs(ds[0][0]/-0.01/sl[0]-1) < 0.05 and abs(ds[1][0]/0.01/sl[0]-1) < 0.05; ok &= good
        print(f"   w_l={wl}: exact d1'(0) = {sl[0]:+.6f}, d2'(0) = {sl[1]:+.6f};  d1/n at n=-0.01, +0.01: {ds[0][0]/-0.01:+.6f}, {ds[1][0]/0.01:+.6f}  {'OK' if good else 'FAIL'}")
if __name__ == "__main__":
    print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)
