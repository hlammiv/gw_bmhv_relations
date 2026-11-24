"""F3: continuation in the transverse dimension n (real), radial equations, no closed forms assumed.

Hedgehog, W = w r^2/2 + lam r^4/4 (confining, anharmonic so that nothing is accidentally degenerate).
 (a) integer n: union over l of the radial 0-form spectra with multiplicity harm_deg(l,n) reproduces the
     brute-force (Cartesian) spectrum of Q^dag Q on 0-forms.
 (b) singlet sector for real n: lowest eigenvalue of H0(l=0) is 0 (zero mode, 4D chirality +), the L-handed
     partner operator H1s has no zero mode and spec(H1s) = spec(H0,l=0) minus {0}.   Weight of the sector: 1.
 (c) gap as a function of n in (-1,4].
 (d) endpoint sampling: Z0(t;n) = sum_l harm_deg(l,n) sum_j exp(-t E_lj(n)) -> exp(-t V(0)) = 1 as n -> 0.
Scalar bubble m = c r^2 - m0:
 (e) Zb(t;n)/N_n = sum_l C(l+n-2,l) sum_j exp(-t E_lj) -> exp(-t m0^2) as n -> 0 (a constant mass m(0), no wall).
 (f) lowest mass vs n.
"""
import sys
import numpy as np, scipy.sparse as sp
from tf_common import Bosons, fermions, low_spectrum
from tf_radial import *

w, lam, b = 1.0, 0.15, 1.4
ok = True
print("(a) integer n: radial 0-form spectrum vs brute force")
for n, K in [(1, 40), (2, 22), (3, 18)]:
    B = Bosons(n, K + 3, b)
    f = w * B.id + lam * B.r2
    # Q on 0-forms: components (d_a + W_a) phi, a=1..n  -> stack rows
    Q = sp.vstack([(B.d[a] + f @ B.x[a]) for a in range(n)]).tocsr()
    cols = np.where(B.N <= K)[0]
    e_b = low_spectrum(Q, cols, 8)
    pred = []
    for l in range(0, 7):
        if n == 1 and l > 1: break
        mult = int(round(harm_deg(l, float(n))))
        for e in eig_sorted(H0_hedgehog(l, float(n), w, lam, b)).real[:8]: pred += [e] * mult
    pred = np.sort(pred)[:8]
    d = np.max(np.abs(e_b - pred))
    good = d < 2e-4; ok &= good
    print(f"  n={n}: brute {np.array2string(e_b[:7], precision=5)}\n        radial {np.array2string(pred[:7], precision=5)}  max dev {d:.1e} {'OK' if good else 'FAIL'}")

print("\n(b,c) singlet sector for real n: zero mode, partner, gap")
print("    n      E0(R,0-form)   min E(L, g dr)   gap(l=0)    gap(l=1)   max|spec(L)-spec(R)\\0|  max|Im E|")
for n in [4, 3, 2.5, 2, 1.5, 1, 0.5, 0.1, 0.01, 0.0, -0.1, -0.5, -0.9]:
    e0 = eig_sorted(H0_hedgehog(0, n, w, lam, b, N=80))
    e1 = eig_sorted(H0_hedgehog(1, n, w, lam, b, N=80))
    eL = eig_sorted(H1s_hedgehog(n, w, lam, b, N=80))
    pair = np.max(np.abs(e0.real[1:7] - eL.real[:6]))
    im = max(np.max(np.abs(e0.imag[:8])), np.max(np.abs(eL.imag[:8])))
    good = abs(e0[0]) < 1e-6 and eL.real[0] > 1.5 and pair < 1e-5 and im < 1e-9
    ok &= good
    print(f"  {n:5.2f}   {e0.real[0]:+.2e}     {eL.real[0]:.6f}     {e0.real[1]:.6f}   {e1.real[0]:.6f}     {pair:.1e}            {im:.1e}  {'OK' if good else 'FAIL'}")

print("\n(d) endpoint sampling, hedgehog 0-forms: Z0(t;n) - 1, with the weights of l=0,1,2 shown")
print("    n     h_0  h_1    h_2      Z0(t=0.3)-1    Z0(t=1)-1")
vals = {}
for n in [1.0, 0.5, 0.2, 0.1, 0.05, 0.01, 0.0, -0.05, -0.1]:
    Z = np.zeros(2)
    for l in range(0, 40):
        h = harm_deg(l, n)
        if h == 0: continue
        e = eig_sorted(H0_hedgehog(l, n, w, lam, b, N=80)).real[:60]
        Z += h * np.array([np.sum(np.exp(-0.3 * e)), np.sum(np.exp(-1.0 * e))])
    vals[n] = Z - 1
    print(f"  {n:5.2f}   {harm_deg(0,n):.0f}  {harm_deg(1,n):+.2f}  {harm_deg(2,n):+.3f}    {Z[0]-1:+.6f}     {Z[1]-1:+.6f}")
good = np.max(np.abs(vals[0.0])) < 1e-6 and abs(vals[0.01][1] / vals[0.1][1] - 0.1) < 0.02
ok &= good
print("   Z0 -> 1 at n=0 and Z0-1 = O(n):", 'OK' if good else 'FAIL')
# harmonic cross-check of the same code path: Z0 must equal (1-q^2)^(-n), q=e^{-2wt}
n = 0.37; t = 0.3; Z = 0
for l in range(0, 60):
    e = eig_sorted(H0_hedgehog(l, n, 1.0, 0.0, 1.0, N=60)).real[:50]
    Z += harm_deg(l, n) * np.sum(np.exp(-t * e))
ex = (1 - np.exp(-2 * t))**(-n)
good = abs(Z - ex) < 1e-6; ok &= good
print(f"   harmonic check n=0.37, t=0.3: sum over sectors {Z:.8f}  vs (1-e^(-2wt))^(-n) = {ex:.8f}  {'OK' if good else 'FAIL'}")

print("\n(e,f) scalar bubble m = r^2 - m0 (c=1, m0=4): continuation in n")
c, m0, bb = 1.0, 4.0, 2.0
print("    n     lowest m (l=0)  (n-1)/(2 r0)   lowest m (l=1)   [Zb/N_n](t=0.05)   exp(-t m0^2)")
zb = {}
for n in [3.0, 2.0, 1.5, 1.0, 0.5, 0.2, 0.1, 0.01, 0.0, -0.1]:
    Z = 0.0; low = []
    for l in range(0, 40):
        cdeg = binom_poly(n - 2, l)
        e = eig_sorted(HTT_bubble(l, n, c, m0, bb, N=90)).real
        if l < 2: low.append(np.sqrt(abs(e[0])))
        if cdeg == 0: continue
        Z += cdeg * np.sum(np.exp(-0.05 * e[:120]))
    zb[n] = Z
    print(f"  {n:5.2f}    {low[0]:.5f}       {abs(n-1)/(2*np.sqrt(m0/c)):.5f}       {low[1]:.5f}        {Z:.6f}          {np.exp(-0.05*m0**2):.6f}")
good = abs(zb[0.0] - np.exp(-0.05 * m0**2)) < 1e-5; ok &= good
print("   bubble at n=0 = single state of mass |m(0)|:", 'OK' if good else 'FAIL')
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
