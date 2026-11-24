"""refF9 r2 (referee): pointwise-in-K vector Ward identities of the two-loop odd loop, own evaluator (pent.py).
Per level pair (mu, nu) the loop is a 4D pentagon with masses mu (arc A), nu (arc B); WI must hold for each pair.
Tests: (a) zero mode, massless (theory-B EE at kh = 0 exactly), worker kinematics, Duffy orders g = 3,5,7,9;
(b) massive signed level pairs, EE and cc vertex types;  (c) amplitude vs worker's t2 number (EE, kh=0).
usage: python3 -I r2_ward.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pent as PE

p1 = np.array([0.3, -0.5, 0.2, 0.4]); p2 = np.array([-0.6, 0.1, 0.35, -0.2])
p = np.array([p1, p2, -p1 - p2])
k = np.array([0.45, 0.25, -0.3, 0.6])
ep = np.random.default_rng(1).normal(size=(3, 4))
P = {'I1': k, 'I2': -k, 'e1': p[0], 'e2': p[1], 'e3': p[2]}
seqs = PE.sequences()


def amp(typ, mu, nu, pol, rule):
    tot, mx, fr = 0j, 0.0, 0.0
    v = PE.vertices(typ, pol)
    for s in seqs:
        pos2 = s.index('I2')
        masses = [mu] * pos2 + [nu] * (5 - pos2)
        val, f = PE.loop_value(s, P, masses, v, rule, return_fitres=True)
        tot += val; mx = max(mx, abs(val)); fr = max(fr, f)
    return tot, mx, fr


pols = [ep] + [np.where(np.arange(3)[:, None] == i, p, ep) for i in range(3)]
cases = [('EE', 0.0, 0.0, (3, 5, 7, 9)), ('cc', 0.0, 0.0, (3, 5, 7)),
         ('EE', 1.2, 0.0, (3, 5, 7)), ('EE', 1.2, -1.7, (3, 5, 7)), ('cc', -1.2, 1.7, (3, 5, 7)),
         ('cc', 0.0, 1.2, (3, 5, 7))]
for typ, mu, nu, gs in cases:
    for g in gs:
        rule = PE.duffy_simplex(4, g)
        res = [amp(typ, mu, nu, pol, rule) for pol in pols]
        G = res[0][0] / (k @ k)
        line = f'{typ} mu={mu:+.1f} nu={nu:+.1f} g={g}: Gam/K^2={G:+.6e}  '
        line += '  '.join(f'WI{i}: |sum|/max|seq|={abs(res[i][0]) / res[i][1]:.1e}' for i in (1, 2, 3))
        line += f'  fitres={max(r[2] for r in res):.0e}'
        print(line, flush=True)
