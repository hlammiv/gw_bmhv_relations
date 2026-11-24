"""refF7 / r1: independent recomputation of Theorem 1 (ray limits) and its corollaries, two 4D momentum sets.

Own triangle (rf7_common.Triangle): chiral gammas, loop average by second differences, vertex-clustered simplex,
log-T trapezoid; three-insertion transverse factors in the closed form verified in r0.
 (1) Gamma_PT (all khat = 0, explicit proper-time cutoff): Bose symmetric, |C| = 1/12 pi^2; one-bulk-leg F(0.5)
 (2) analytic L: (1/32pi^2) sum_orient int [-(1-2w2) N12 + (1-2w1) N13 - (1-2w3) N23] = C eps[k1(w3-w2)+...]
 (3) ray limits on referee-chosen rays (n = 2, 3, antiparallel, near-cancelling V), s = 1e-2, 3e-3, 1e-3; set A and B
 (4) convergence rate: s^2 or s^2 log s
 (5) omega independence
 (6) Khat = 0, delta -> 0;  Khat -> 0 at fixed delta (1/|Khat|)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rf7_common import Triangle, legdiv, fit_local, EPS, tr3, I4

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

ORDER = int(sys.argv[1]) if len(sys.argv) > 1 else 16
sets = {'A': (np.array([0.3, -0.5, 0.2, 0.7]), np.array([-0.4, 0.1, 0.6, -0.2])),
        'B': (np.array([0.55, 0.2, -0.35, 0.1]), np.array([0.05, -0.6, 0.25, 0.45]))}
tri = Triangle(order=ORDER, lo=-48.0, hi=36.0, dv=0.05)
print(f'simplex order {ORDER}, {len(tri.W)} nodes; log T in [-48, 36], step 0.05')


def Lpred(wv, k1, k2, k3, C):
    v = k1 * (wv[2] - wv[1]) + k2 * (wv[0] - wv[2]) + k3 * (wv[1] - wv[0])
    return C * np.einsum('mxys,s->mxy', EPS, v)


def wmap(v):
    V = v.sum(0)
    return v @ V / (V @ V)


base = {}
for lab, (k2, k3) in sets.items():
    k1 = -k2 - k3
    D, *_ = tri.numerators(k1, k2, k3)
    Gs, _, _ = tri.full(k1, k2, k3, np.zeros((3, 1)), 1.0)
    C, r = legdiv(Gs, k1, k2, k3)
    check(f'(1)[{lab}] Gamma_PT: leg divergences equal, |C| 12pi^2 = 1, phase +i', np.allclose(C, C[0], rtol=1e-8) and r < 1e-8
          and abs(C[0] * 12 * np.pi**2 / 1j - 1) < 1e-7, f'C 12pi^2/i = {np.round(C * 12 * np.pi**2 / 1j, 9)}; min Delta {D.min():.1e}')
    Gs2, _, _ = tri.full(k1, k2, k3, np.zeros((3, 1)), 1.0, cut=1e-10)
    check(f'(1)[{lab}] Gamma_PT cutoff independent (1e-14 vs 1e-10)', np.abs(Gs - Gs2).max() < 1e-10 * np.abs(Gs).max(),
          f'{np.abs(Gs - Gs2).max() / np.abs(Gs).max():.1e}')
    base[lab] = (k1, k2, k3, Gs, C[0])

k1, k2, k3, Gs, C = base['A']
G1, _, _ = tri.full(k1, k2, k3, np.array([[1.0], [0], [0]]), 1.0)
F = legdiv(G1, k1, k2, k3)[0][0] / (3 * C)
check('(1) one bulk leg, lam = 0.5: F = 0.7186193 (F4, refF6)', abs(F - 0.7186193) < 3e-7, f'F = {F.real:.8f}')

# (2) analytic L from the pair numerators, my own chain-position mapping
def L_analytic(wv, k1, k2, k3):
    out = 0
    for (a, b, c, wc, tp) in ((k1, k2, k3, wv, False), (k1, k3, k2, wv[[0, 2, 1]], True)):
        D, N0, L2, N12, N13, N23 = tri.numerators(a, b, c)
        Lo = np.einsum('n,nmxy->mxy', tri.W, -(1 - 2 * wc[1]) * N12 + (1 - 2 * wc[0]) * N13 - (1 - 2 * wc[2]) * N23)
        out = out + (np.transpose(Lo, (0, 2, 1)) if tp else Lo)
    return out / (32 * np.pi**2)

rays = {'n=2 random': np.array([[0.9, -0.3], [0.2, 0.7], [-0.4, 0.1]]),
        'n=3 random': np.array([[0.1, -0.6, 0.5], [0.7, 0.3, -0.2], [-0.3, 0.4, 0.6]]),
        '(q,-q,q)': np.array([[1.0], [-1.0], [1.0]]),
        'leg 2 only': np.array([[0.0], [1.0], [0.0]]),
        'uniform': np.array([[0.3, 0.4], [0.3, 0.4], [0.3, 0.4]]),
        'near-cancel V': np.array([[1.0, 0.0], [-0.5, 0.8], [-0.45, -0.8]])}
for lab in ('A', 'B'):
    k1, k2, k3, Gs, C = base[lab]
    worst = 0
    for nm, v in rays.items():
        wv = wmap(v)
        worst = max(worst, np.abs(L_analytic(wv, k1, k2, k3) - Lpred(wv, k1, k2, k3, C)).max() / np.abs(Gs).max())
    check(f'(2)[{lab}] analytic L from pair numerators = C eps[k1(w3-w2)+k2(w1-w3)+k3(w2-w1)] (C itself has 1e-8 quadrature error)', worst < 1e-6, f'{worst:.1e}')

# (3)+(4) ray limits
print('\n(3) ray limits: leg anomalies/C vs 3w; fitted local coefficients (a,b) of eps(a k2 + b k3) vs predicted')
for lab in ('A', 'B'):
    k1, k2, k3, Gs, C = base[lab]
    nrm = np.abs(Gs).max()
    for nm, v in rays.items():
        wv = wmap(v)
        pa, pb = wv[0] + wv[1] - 2 * wv[2], 2 * wv[1] - wv[0] - wv[2]
        devs = []
        svals = (1e-2, 3e-3, 1e-3) if lab == 'A' else (1e-2, 1e-3)
        for s in svals:
            G, _, _ = tri.full(k1, k2, k3, s * v, 1.0)
            devs.append(np.abs(G - Gs - Lpred(wv, k1, k2, k3, C)).max() / nrm)
        c, _ = legdiv(G, k1, k2, k3)
        a, b, res = fit_local(G - Gs, k2, k3)
        print(f'  [{lab}] {nm:14s} 3w = {np.round(3 * wv, 4)}  measured {np.round((c / C).real, 5)};  (a,b)/C = ({(a/C).real:.5f},{(b/C).real:.5f})'
              f' pred ({pa:.5f},{pb:.5f}) fit-resid {res:.1e};  dev ' + ', '.join(f'{d:.1e}' for d in devs))
        check(f'(3)[{lab}] ray {nm}: lim Gamma = Gamma_PT + L(w)', devs[-1] < 3e-5 * max(1, np.abs(wv).max())
              and np.allclose((c / C).real, 3 * wv, atol=2e-4 * max(1, np.abs(3 * wv).max())))
        if lab == 'A':
            r1, r2 = devs[0] / devs[1], devs[1] / devs[2]
            # s^2: ratio (10/3)^2 = 11.1 and 9;  s^2 log(1/s): 11.1*log(1e-2)/log(3e-3) = 9.0, 9*log(3e-3)/log(1e-3) = 7.4
            print(f'      (4) ratios per step: {r1:.2f} (s^2: 11.11, s^2 ln s: 9.01), {r2:.2f} (s^2: 9.00, s^2 ln s: 7.43)')

# (5) omega independence
k1, k2, k3, Gs, C = base['A']
v = rays['n=3 random']
for om in (0.5, 2.0):
    Gso, _, _ = tri.full(k1, k2, k3, np.zeros((3, 1)), om)
    G, _, _ = tri.full(k1, k2, k3, 1e-3 * v, om)
    c, _ = legdiv(G, k1, k2, k3)
    check(f'(5) omega = {om}: ray limit = 3w, Gamma_PT omega-independent', np.allclose((c / C).real, 3 * wmap(v), atol=3e-4)
          and np.abs(Gso - Gs).max() < 1e-12 * np.abs(Gs).max(), f'{np.round((c / C).real, 5)}')

# (6) Khat = 0 and the singular approach
v0 = np.array([[0.5, 0.25], [-0.25, -0.75], [-0.25, 0.5]])   # sums to 0 exactly in binary
for s in (0.1, 0.03, 0.01):
    kh0 = s * v0; kh0[2] = -kh0[0] - kh0[1]          # exact Khat = 0 after rounding (else Khat ~ 1e-17 is singular)
    assert np.all(kh0.sum(0) == 0)
    G, _, _ = tri.full(k1, k2, k3, kh0, 1.0)
    c, _ = legdiv(G, k1, k2, k3)
    print(f'   Khat = 0, s = {s}: |G - G_PT|/|G_PT| = {np.abs(G - Gs).max() / np.abs(Gs).max():.2e}, legs {np.round((c / C).real, 5)}')
check('(6) Khat = 0, delta -> 0: Gamma -> Gamma_PT', np.abs(G - Gs).max() / np.abs(Gs).max() < 1e-4)
s = 0.05
for eta in (1e-1, 1e-2, 1e-3):
    vv = v0.copy(); vv[1, 1] += eta
    G, _, _ = tri.full(k1, k2, k3, s * vv, 1.0)
    c, _ = legdiv(G, k1, k2, k3)
    wv = wmap(vv)
    rel = np.abs((c / C).real - 3 * wv).max() / np.abs(3 * wv).max()
    check(f'(6) eta = {eta}: legs follow 3w = {np.round(3 * wv, 2)}', rel < 5e-3, f'measured {np.round((c / C).real, 2)}, rel {rel:.1e}')
# also: at fixed eta, how small must s be?  (non-uniformity in direction)
eta = 1e-2
vv = v0.copy(); vv[1, 1] += eta
wv = wmap(vv)
for s in (0.5, 0.2, 0.05):
    G, _, _ = tri.full(k1, k2, k3, s * vv, 1.0)
    c, _ = legdiv(G, k1, k2, k3)
    print(f'   eta = 1e-2, s = {s}: legs/(3w) = {np.round((c / C).real / (3 * wv), 4)}')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
