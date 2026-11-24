"""refF8 / r5: profile rule for the BOX with the TRUE regulated amplitude (Monte Carlo over Gaussian profiles).
Mixed ordering (G, G, G, B) with widths (1, 1, 1, sqrt(rho)) eps, rho = 2, n = 3 transverse directions.
Each sample: khat_i ~ N(0, eps^2 sigma_i^2 I_3); evaluate the theory-B box A(khat) (true amplitude, no ray limit,
no analytic L).  Report
  (i)  the sample mean of the eps-coefficient of A - A_4D vs the rule prediction L_box(E[w]), E[w_i] = sigma_i^2/sum,
  (ii) the control variate d = A - A_4D - L_box(w(khat)) sample by sample (tests uniformity of the ray limit over
       directions, including near-cancelling Khat), and the mean of L_box(w(khat)) (pure w statistics).
Usage: python3 r5_profileMC.py [box order] [samples] [eps]
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rf8_common import Amp, EPS, wmap

OB = int(sys.argv[1]) if len(sys.argv) > 1 else 8
NS = int(sys.argv[2]) if len(sys.argv) > 2 else 16
ep = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
box = Amp(4, OB, vlo=-34.0, vhi=32.0, dv=0.08)
k4 = np.array([[-0.37, 0.22, 0.31, 0.08], [0.15, -0.41, 0.26, -0.33], [0.29, 0.18, -0.12, 0.45]]); k4 = np.vstack([k4, -k4.sum(0)])
rho = 2.0
sig = np.sqrt(np.array([1.0, 1.0, 1.0, rho]))
Ew = sig**2 / (sig**2).sum()
lam = np.array([-1, 1, -1, 1]) / (16 * np.pi**2)       # L_box = eps * sum lam_i w_i (claim)
epsc = lambda M: np.sum(M * EPS) / 24.0
A0 = box(k4)
pred = lam @ Ew
print(f'   rule prediction: E[w] = {np.round(Ew, 4)}, eps-coef of L_box = {pred:.6e}; |A_4D| = {np.abs(A0).max():.4e}', flush=True)
rng = np.random.default_rng(88)
c_true, c_w, devs = [], [], []
for i in range(NS):
    t0 = time.time()
    kh = rng.normal(size=(4, 3)) * sig[:, None] * ep
    A = box(k4, kh)
    w = wmap(kh)
    c = epsc(A - A0).real; cw = lam @ w
    d = np.abs(A - A0 - lam @ w * EPS).max() / np.abs(A0).max()
    c_true.append(c); c_w.append(cw); devs.append(d)
    print(f'   sample {i:2d}: |Khat|/eps = {np.linalg.norm(kh.sum(0)) / ep:.3f}, w = {np.round(w, 3)}, eps-coef true {c:.5e}, '
          f'L_box(w) {cw:.5e}, |A - A4D - L_box(w)|/|A4D| = {d:.1e} ({time.time()-t0:.0f}s)', flush=True)
c_true, c_w, devs = map(np.array, (c_true, c_w, devs))
se = lambda x: x.std(ddof=1) / np.sqrt(len(x))
print(f'\n   mean eps-coef (true amplitude) = {c_true.mean():.5e} +- {se(c_true):.1e}; prediction L_box(E[w]) = {pred:.5e}')
print(f'   mean L_box(w(khat)) = {c_w.mean():.5e} +- {se(c_w):.1e} (same samples)')
print(f'   control variate: mean(true - L_box(w)) = {(c_true - c_w).mean():.2e} +- {se(c_true - c_w):.1e}  (relative to |pred|: '
      f'{abs((c_true - c_w).mean()) / abs(pred):.1e}); max per-sample dev {devs.max():.1e}')
ok = abs((c_true - c_w).mean()) < 0.02 * abs(pred) and abs(c_true.mean() - pred) < 3 * se(c_true) + 0.02 * abs(pred)
print('PASS' if ok else 'FAIL', 'true-amplitude profile average = A_4D + L_box(E[w]) within MC error')
raise SystemExit(0 if ok else 1)
