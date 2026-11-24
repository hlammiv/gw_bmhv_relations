"""refF9 r3 (referee): Gamma(p, -p-q, q) as q -> 0 at one loop (Bose-symmetric triangle, the anomaly) and at two
loops at fixed K (theory-B EE part at kh = 0 = massless zero mode, and one massive cc level pair), own evaluator.
Expect: one loop -> C eps(e1,e2,e3,p) with |C| = 1/(12 pi^2); two loop -> 0 linearly in q.
Also the one-loop WI defects p_i.Gamma on each leg (anomaly per leg).
usage: python3 -I r3_softleg.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pent as PE

pp = np.array([0.3, -0.5, 0.2, 0.4])
qh = np.array([0.2, 0.7, -0.4, 0.3]); qh /= np.linalg.norm(qh)
k = np.array([0.45, 0.25, -0.3, 0.6])
ep = np.random.default_rng(1).normal(size=(3, 4))
C = 1 / (12 * np.pi ** 2)
r1 = PE.duffy_simplex(2, 60)


def one_loop(p, pol):
    P = {'e1': p[0], 'e2': p[1], 'e3': p[2]}
    v = PE.vertices('EE', pol)
    tot, cst = 0j, 0j
    for s in (('e1', 'e2', 'e3'), ('e1', 'e3', 'e2')):
        val, fr, c = PE.loop_value(s, P, [0.0] * 3, v, r1, return_fitres=True, oneloop=True, deg=3)
        tot += val; cst += c
    return tot, cst


print('one loop:')
for eta in (0.4, 0.1, 0.025, 0.00625):
    q = eta * qh
    p = np.array([pp, -pp - q, q])
    G, cst = one_loop(p, ep)
    ref = PE.eps4(ep[0], ep[1], ep[2], pp)
    wi = []
    for i in range(3):
        pol = ep.copy(); pol[i] = p[i]
        g, _ = one_loop(p, pol)
        j, l = [m for m in range(3) if m != i]
        wi.append(g / (C * PE.eps4(ep[j], ep[l], p[j], p[l])))
    print(f'  eta={eta}: Gam1/(C eps(e1,e2,e3,p)) = {G / (C * ref):+.6f}   const*int c1 = {abs(cst):.1e}   '
          f'leg defects /(C eps(e_j,e_l,p_j,p_l)) = ' + ', '.join(f'{x:+.5f}' for x in wi), flush=True)

print('two loops at fixed K:')
for typ, mu, nu in (('EE', 0.0, 0.0), ('cc', 1.2, -1.7)):
    for g in (5, 7):
        rule = PE.duffy_simplex(4, g)
        for eta in (0.4, 0.2, 0.1, 0.05):
            q = eta * qh
            p = np.array([pp, -pp - q, q])
            P = {'I1': k, 'I2': -k, 'e1': p[0], 'e2': p[1], 'e3': p[2]}
            v = PE.vertices(typ, ep)
            tot, mx = 0j, 0.0
            for s in PE.sequences():
                pos2 = s.index('I2')
                val = PE.loop_value(s, P, [mu] * pos2 + [nu] * (5 - pos2), v, rule)
                tot += val; mx = max(mx, abs(val))
            ref = PE.eps4(ep[0], ep[1], ep[2], pp)
            print(f'  {typ} mu={mu} nu={nu} g={g} eta={eta}: Gam2/K^2 = {tot / (k @ k):+.4e}  '
                  f'|Gam2|/max|seq| = {abs(tot) / mx:.3e}  Gam2/(K^2 C eps) = {tot / (k @ k) / (C * ref):+.4e}', flush=True)
