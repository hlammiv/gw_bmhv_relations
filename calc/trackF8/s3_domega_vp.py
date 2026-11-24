"""S3 (Track F8): which non-polynomial O(n) remainder meets a 1/n pole at two loops in the photon exchange.

Two-loop counterterm graph of the zero-mode exchange: the one-loop fermion loop with one insertion of the profile
counterterm delta_omega X/omega on the loop line (X = dW.(psi^dag+psi); S1: delta_omega/omega = 3 x pole, gauge
independent).  It equals delta_omega_l d/d omega_l of the one-loop exchange at FIXED external profiles w_a, w_b.
Write (h2 notation, k^2 = 1)  m_i = m_i^ref(n; w_a, w_b) + d_i(n; w_l, w_a, w_b),  d_i = n r_i + O(n^2).
m_i^ref does not depend on the loop profile w_l (h2, species test), so the counterterm graph is
      (delta_omega_l)  d d_i / d omega_l  =  (3 pole) n  w_l dr_i/dw_l  + O(n)  =  finite,   F_i = w_l dr_i/dw_l |_{w_l=w_a=w_b=w}.
If F_i != 0 and is non-polynomial in k^2/w, this is a finite non-local O(n^0) term of a two-loop counterterm graph, which
must cancel against the soft-outer region of the two-loop graphs with a self-energy subgraph on the loop (whose pole
is the same operator X: S1).  This script computes r_i and F_i.

r_i is computed directly as the n-derivative at n = 0 of the d_i integrand (lnW and lnW_ref are exactly linear in n,
xi does not depend on n):  d(f1)/dn|_0 = e^{-T M2}[-2 M2 (l - l_ref) + xi - xi_ref],  d(f2)/dn|_0 = e^{-T M2} 2 M2 (l - l_ref).
Checks: r_i(w) against h2's two-sided extrapolations of d_i/n (0.14912/0.14910, 0.37156/0.37138, 1.1317/1.1297 for r_1;
-0.0936, -0.1750, -0.568 for r_2) and against d_i/n at n = +-0.02 computed here with h2's integrand.
"""
import sys
import numpy as np
from scipy.special import roots_laguerre, roots_legendre

# ---- h2's integrand (copied from calc/trackF/h2_vacpol_folded.py, function pieces, unchanged)
def pieces(n, w, s1, s2, x, T, wa=None, wb=None):
    wa = w if wa is None else wa; wb = w if wb is None else wb
    t1 = x * T; t2 = (1 - x) * T
    u1 = np.exp(-2 * w * t1); u2 = np.exp(-2 * w * t2); q = u1 * u2
    omq = -np.expm1(-2 * w * T)
    b = (u1 + u2) / (4 * w * omq)
    cross = np.expm1(-2 * w * t1) * np.expm1(-2 * w * t2) / omq
    e1 = s1 + 1 / (4 * wa) + cross / (4 * w); e2 = s2 + 1 / (4 * wb) + cross / (4 * w)
    Delta = e1 * e2 + b * (e1 + e2)
    lnW = n * (np.log1p(q) - np.log(omq)) - 0.5 * n * np.log(Delta)
    dif = (np.expm1(-2 * w * t2) - np.expm1(-2 * w * t1)) / omq
    xi = b / (4 * Delta) * ((2 * x - 1) * dif - (u1 + u2) / (1 + q))
    S = s1 + s2
    A = 1 / (4 * wa) + 1 / (4 * wb)
    lnWref = n * np.log(2.0) - 0.5 * n * np.log(T) - 0.5 * n * np.log(S + A)
    xiref = -x * (1 - x) / (S + A)
    return lnW, xi, lnWref, xiref

NL = 32
sl, wl = roots_laguerre(NL)
hv = 0.125; vv = np.arange(-30.0, 30.0 + hv / 2, hv); xg = 1 / (1 + np.exp(-vv)); wx = xg * (1 - xg) * hv
hT = 0.1; Tg = np.exp(np.arange(-40.0, 14.0 + hT / 2, hT))
X = xg[:, None]; T = Tg[None, :]; M2 = X * (1 - X); eT = np.exp(-T * M2)

def r_deriv(wl_, wa, wb):
    r1 = r2 = 0.0
    for i, s1 in enumerate(sl):
        for j, s2 in enumerate(sl):
            lW, xi, lWr, xir = pieces(1.0, wl_, s1, s2, X, T, wa, wb)    # n = 1 gives l = lnW/n
            dl = lW - lWr
            f1 = eT * (-2 * M2 * dl + xi - xir); f2 = eT * dl * 2 * M2
            r1 += wl[i] * wl[j] * np.sum(wx[:, None] * f1) * hT; r2 += wl[i] * wl[j] * np.sum(wx[:, None] * f2) * hT
    return r1, r2

def d_over_n(n, wl_, wa, wb):
    r1 = r2 = 0.0
    for i, s1 in enumerate(sl):
        for j, s2 in enumerate(sl):
            lW, xi, lWr, xir = pieces(n, wl_, s1, s2, X, T, wa, wb)
            W = np.exp(lW); Wr = np.exp(lWr)
            f1 = eT * (W * (n * xi - 2 * M2) - Wr * (n * xir - 2 * M2)); f2 = eT * (W - Wr) * 2 * M2
            r1 += wl[i] * wl[j] * np.sum(wx[:, None] * f1) * hT; r2 += wl[i] * wl[j] * np.sum(wx[:, None] * f2) * hT
    return r1 / n, r2 / n

ok = True
def check(name, val, ref, tol):
    global ok
    good = abs(val - ref) <= tol * max(1.0, abs(ref)); ok &= good
    print(f"   {name}: {val:+.6f} vs {ref:+.6f}  {'OK' if good else 'FAIL'}", flush=True)

print("1. r_i = d d_i/dn at n=0 (same species) vs h2 and vs d_i/n at n = +-0.02 (symmetric average)")
h2ref = {0.3: (0.14911, -0.0936), 1.0: (0.37147, -0.1750), 5.0: (1.1307, -0.568)}
rr = {}
for w in (0.3, 1.0, 5.0):
    r1, r2 = r_deriv(w, w, w); rr[w] = (r1, r2)
    a = d_over_n(-0.02, w, w, w); b = d_over_n(0.02, w, w, w)
    print(f"  w/k^2 = {w}:  r1 = {r1:+.6f}, r2 = {r2:+.6f}")
    # h2's numbers are LINEAR extrapolations of d/n from n = +-0.05, +-0.1 (bias O(h^2), up to 0.7% at w = 5)
    check("r1 vs h2 two-sided extrapolation (1% : h2 linear)", r1, h2ref[w][0], 1e-2)
    check("r2 vs h2 (1%)", r2, h2ref[w][1], 1e-2)
    check("r1 vs [d1/n(-0.02)+d1/n(0.02)]/2", r1, 0.5 * (a[0] + b[0]), 1e-3)
    check("r2 vs [d2/n(-0.02)+d2/n(0.02)]/2", r2, 0.5 * (a[1] + b[1]), 1e-3)

print("\n2. F_i = w_l d r_i / d w_l at w_l = w_a = w_b = w  (central difference in ln w_l, steps 0.05 and 0.1)")
res = []
for w in (0.1, 0.3, 1.0, 3.0, 5.0, 20.0):
    out = []
    for hl in (0.05, 0.1):
        rp = r_deriv(w * np.exp(hl), w, w); rm = r_deriv(w * np.exp(-hl), w, w)
        out.append(((rp[0] - rm[0]) / (2 * hl), (rp[1] - rm[1]) / (2 * hl)))
    F1 = (4 * out[0][0] - out[1][0]) / 3; F2 = (4 * out[0][1] - out[1][1]) / 3    # Richardson
    res.append((w, F1, F2))
    print(f"  w/k^2 = {w:5.1f}:  F1 = {F1:+.5f} (h=.05: {out[0][0]:+.5f}, h=.1: {out[1][0]:+.5f})   F2 = {F2:+.5f}", flush=True)
    good = abs(out[0][0] - out[1][0]) < 2e-2 * max(1, abs(F1)); ok &= good
# non-polynomial: F at k^2/w -> 0 and -> infinity behaves like a log / does not fit a polynomial in z = k^2/w
F1s = np.array([r[1] for r in res]); zs = np.array([1 / r[0] for r in res])
nonzero = np.max(np.abs(F1s)) > 1e-2; ok &= nonzero
print(f"  F1 nonzero: {'OK' if nonzero else 'FAIL'};  values vs z = k^2/w: " + ", ".join(f"z={z:.3g}: {f:+.4f}" for z, f in zip(zs, F1s)))
# test: quadratic polynomial in z fitted to the three smallest z does not predict the others
order = np.argsort(zs); zf = zs[order]; Ff = F1s[order]
cpoly = np.polyfit(zf[:3], Ff[:3], 2); pred = np.polyval(cpoly, zf[3:])
print("  quadratic fit in z through z = %.3g, %.3g, %.3g predicts" % tuple(zf[:3]),
      ", ".join(f"{p:+.3f} (actual {a:+.3f})" for p, a in zip(pred, Ff[3:])))
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
