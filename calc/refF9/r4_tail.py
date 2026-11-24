"""refF9 r4 (referee): large-K tail of the fixed-K two-loop odd function, pure-4D part (theory-B EE at kh = 0 =
massless zero mode, 4D Feynman-gauge photon), with a quadrature that resolves the soft layers (a = sum_{arc A} x
-> 0, 1; pent.layer_rule).  Average over the 4D cross-polytope (+-e_i; Gamma(K) = Gamma(-K)), a 3-design of S^3.
If the subdivergences cancel after the angular average, avg(|K|^4 Gamma/K^2) -> 0 like (p/K)^2 (up to logs)
while the individual directions stay O(1).
usage: python3 -I r4_tail.py lam [g_in n_tau]
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pent as PE

lam = float(sys.argv[1])
g_in = int(sys.argv[2]) if len(sys.argv) > 2 else 5
n_tau = int(sys.argv[3]) if len(sys.argv) > 3 else 64
p1 = np.array([0.3, -0.5, 0.2, 0.4]); p2 = np.array([-0.6, 0.1, 0.35, -0.2])
p = np.array([p1, p2, -p1 - p2])
ep = np.random.default_rng(1).normal(size=(3, 4))
tau_max = 2 * np.log(lam / 0.3) + 14
rules = {pA: PE.layer_rule(pA, 5 - pA, g_in, n_tau, tau_max) for pA in (1, 2, 3, 4)}
v = PE.vertices('EE', ep)
dirs = [np.eye(4)[i] for i in range(4)]
if len(sys.argv) > 4:
    dirs = [np.array([0.45, 0.25, -0.3, 0.6]) / np.linalg.norm([0.45, 0.25, -0.3, 0.6])]
vals = []
for d in dirs:
    k = lam * d
    P = {'I1': k, 'I2': -k, 'e1': p[0], 'e2': p[1], 'e3': p[2]}
    cl = {'SE': 0j, 'V': 0j}
    for s in PE.sequences():
        pos2 = s.index('I2')
        val = PE.loop_value(s, P, [0.0] * 5, v, rules[pos2])
        cl['SE' if pos2 in (1, 4) else 'V'] += val
    sc = lam ** 4 / (k @ k)
    tot = (cl['SE'] + cl['V']) * sc
    vals.append(tot)
    print(f'lam={lam} dir={d}: lam^4 Gam/K^2: SE={cl["SE"] * sc:+.5e} V={cl["V"] * sc:+.5e} sum={tot:+.5e}', flush=True)
vals = np.array(vals)
print(f'lam={lam} g_in={g_in} n_tau={n_tau}: average = {vals.mean():+.5e}  mean|.| = {np.abs(vals).mean():.5e}  '
      f'ratio = {abs(vals.mean()) / np.abs(vals).mean():.4f}')
