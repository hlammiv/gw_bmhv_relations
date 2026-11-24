"""u4: profile averages for n <= 1  (item (d) of J1).

Profile rule (F5/F6): each external leg carries an independent Gaussian khat_i of variance sigma_i^2 = (eps eps_i)^2;
the rule's local term is L(E[w]), w_i = khat_i.Khat/Khat^2.  For n > 1, E[w_i] = rho_i = sigma_i^2/sum sigma^2
(absolutely convergent).  For n <= 1, E|w_i| = infinity (|Khat|^{-1} tail).
 (d1) n = 1, statistics.  With khat_i = rho_i Khat + eta_i (eta independent of Khat):  w_i = rho_i + eta_i Khat/Khat^2.
      (i)  a regulator that is even in Khat at fixed eta (e.g. Khat^2 -> Khat^2 + delta^2, or |Khat| > delta, or
           relative momenta first) gives rho_i:   E[khat_1 Khat/(Khat^2 + delta^2)] -> rho_1  (2D quadrature);
      (ii) a regulator correlated with sign(eta Khat) gives something else: excluding -delta < Khat < a delta for
           eta > 0 and -a delta < Khat < delta for eta < 0 gives  rho_1 - p_K(0) E|eta| ln a   as delta -> 0.
      So for n = 1 the value rho_i is a prescription (symmetric integration); in dimensional continuation the odd term
      vanishes identically and E[w_i] = rho_i is the analytic continuation of the n > 1 function (a constant in n).
 (d2) n = 1, TRUE amplitude.  Collinear khat_i (the n = 1 configurations).  r = A - Gamma_PT - L(w(khat)) is bounded
      and O(eps^2 log) uniformly, including near-cancelling configurations with |w| up to 1e4, so
      E_PV[A] = Gamma_PT + L(rho) + E[r], E[r] -> 0:  Gauss-Hermite average of r at unequal widths.
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from scipy.integrate import dblquad, quad
from tf10_common import tri_sum, EPS

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

# ---------------------------------------------------------------- (d1)
s1, s2 = 1.0, 0.6
Sig = np.hypot(s1, s2); rho1 = s1**2 / Sig**2; se = s1 * s2 / Sig          # eta = khat_1 - rho_1 Khat ~ N(0, se^2)
g = lambda x, s: np.exp(-x * x / (2 * s * s)) / (s * np.sqrt(2 * np.pi))
print(f'(d1) n = 1, two legs, sigma = ({s1}, {s2}): rho_1 = {rho1:.6f}')
vals = []
for dl in (0.3, 0.1, 0.03, 0.01):
    v = dblquad(lambda q, p: g(p, s1) * g(q, s2) * p * (p + q) / ((p + q)**2 + dl**2), -8 * s1, 8 * s1, -8 * s2, 8 * s2,
                epsabs=1e-10, epsrel=1e-10)[0]
    exact = rho1 * quad(lambda K: g(K, Sig) * K * K / (K * K + dl * dl), -np.inf, np.inf)[0]
    vals.append((dl, v, exact))
    print(f'    even regulator delta = {dl:5.2f}:  E[khat_1 K/(K^2+delta^2)] = {v:.7f}   (rho_1 E[K^2/(K^2+delta^2)] = {exact:.7f})')
check('(d1)(i) even regulator: 2D integral = rho_1 E[K^2/(K^2+delta^2)] -> rho_1',
      max(abs(v - e) for _, v, e in vals) < 1e-6 and abs(vals[-1][1] - rho1) < 0.02 and abs(vals[-1][1] - rho1) < abs(vals[0][1] - rho1))
a = 3.0
pred = rho1 - g(0.0, Sig) * se * np.sqrt(2 / np.pi) * np.log(a)
vals = []
for dl in (0.1, 0.01, 1e-3, 1e-4):
    def Kint(lo_p, lo_m):
        # int over K > lo_p and K < -lo_m of p_K(K)/K
        return quad(lambda K: g(K, Sig) / K, lo_p, np.inf)[0] - quad(lambda K: g(K, Sig) / K, lo_m, np.inf)[0]
    Pall = 1 - quad(lambda K: g(K, Sig), -dl, a * dl)[0]
    odd = se * np.sqrt(2 / np.pi) / 2 * (Kint(a * dl, dl) - Kint(dl, a * dl))
    vals.append(rho1 * Pall + odd)
    print(f'    skew regulator (a = {a}) delta = {dl:7.4f}:  E[w_1] = {vals[-1]:.7f}   (delta -> 0 prediction {pred:.7f})')
check('(d1)(ii) skew regulator: E[w_1] -> rho_1 - p_K(0) E|eta| ln a  (not rho_1): n = 1 average is conditionally convergent',
      abs(vals[-1] - pred) < 5e-4 and abs(pred - rho1) > 0.05)

# ---------------------------------------------------------------- (d2)
C = 1j / (12 * np.pi**2)
ORDER = 20
QUICK = bool(os.environ.get('F10_QUICK'))
if QUICK:
    import tf10_common as tc; ORDER = 4; tc.TSUB = 16
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
ks = [k1, k2, k3]; w = 1.0
G0 = tri_sum(ks, np.zeros((3, 1)), w, order=ORDER)

def Lw(wv):
    v = k1 * (wv[2] - wv[1]) + k2 * (wv[0] - wv[2]) + k3 * (wv[1] - wv[0])
    return C * np.einsum('mxys,s->mxy', EPS, v)

Lscale = np.abs(Lw([1.0, 0, 0])).max()
def resid(kh):
    kh = np.asarray(kh, float)
    K = kh.sum()
    return (tri_sum(ks, kh[:, None], w, order=ORDER) - G0 - Lw(kh * K / K**2)), kh * K / K**2

print('\n(d2) collinear (n = 1) near-cancelling configurations khat = eta +- K/3, eta = eps (1, -1, 0), K = d eps:')
print('     r_even = [r(+K) + r(-K)]/2, r_odd = [r(+K) - r(-K)]/2;  the symmetric (PV) average keeps only r_even')
worst = {}
for eps in ((0.1,) if QUICK else (0.1, 0.03)):
    row = []
    for d in (1.0, 1e-1, 1e-2, 1e-3):
        t0 = time.time()
        eta = eps * np.array([1.0, -1.0, 0.0]); Kv = d * eps / 3 * np.ones(3)
        rp, wv = resid(eta + Kv); rm, _ = resid(eta - Kv)
        re_, ro_ = 0.5 * (rp + rm), 0.5 * (rp - rm)
        wm = np.abs(wv).max()
        row.append(np.abs(re_).max() / Lscale)
        print(f'    eps = {eps:5.2f}, d = {d:.0e}: max|w| = {wm:8.1f},  |r_even|/|L| = {row[-1]:.3e},  |r_odd|/|L| = {np.abs(ro_).max()/Lscale:.3e}'
              f'  (|r_odd|/(|w||L|) = {np.abs(ro_).max()/Lscale/wm:.3e})   [{time.time()-t0:.0f}s]', flush=True)
    worst[eps] = max(row)
check('(d2) even part of the remainder bounded uniformly towards Khat = 0 (and decreasing with eps)',
      worst[0.1] < 0.05 and (QUICK or worst[0.03] < worst[0.1]), 'max |r_even|/|L|: ' + ', '.join(f'eps = {e}: {v:.2e}' for e, v in worst.items()))

widths = np.array([1.0, 1.5, 0.6])
rho = widths**2 / (widths**2).sum()
x, wx = np.polynomial.hermite_e.hermegauss(6); wx = wx / wx.sum()
print(f'\n(d2) Gauss-Hermite (6^3 nodes, khat -> -khat symmetry used) average of r, widths eps x {widths.tolist()}, rho = {np.round(rho, 4).tolist()}')
Lr = np.abs(Lw(rho)).max()
out = []
for eps in (0.2, 0.1, 0.05):
    t0 = time.time()
    acc = 0; mx = 0
    for i in range(6):
        for j in range(6):
            for l in range(3):                       # x_l and -x_l paired by the overall sign flip (r is even)
                kh = eps * widths * np.array([x[i], x[j], x[l]])
                r, _ = resid(kh)
                acc = acc + 2 * wx[i] * wx[j] * wx[l] * r
                mx = max(mx, np.abs(r).max())
    out.append((eps, np.abs(acc).max() / Lr, mx / Lr))
    print(f'    eps = {eps:5.2f}:  |E[r]|/|L(rho)| = {out[-1][1]:.3e},  max |r|/|L(rho)| = {out[-1][2]:.3e}   [{time.time()-t0:.0f}s]', flush=True)
check('(d2) n = 1 symmetric average of the true amplitude -> Gamma_PT + L(rho): E[r] -> 0',
      out[0][1] > out[1][1] > out[-1][1] and out[-1][1] < out[0][1] / 8,      # decrease ~ eps^2 (up to logs)
      f'|L(rho)|/|L(1,0,0)| = {Lr/Lscale:.3f}; E[r] ratio eps 0.2 -> 0.05: {out[0][1]/out[-1][1]:.1f} (eps^2: 16)')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
