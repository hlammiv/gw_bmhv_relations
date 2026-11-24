"""t2: the two-loop gamma5-odd fermion loop of theory B at FIXED internal photon momentum K = (k, kh), all external
legs at khat_e = 0, general (off-shell) external momenta.  Feynman gauge, split into 4D-polarization (EE) and
transverse-polarization (cc) parts of the bulk photon.  24 cyclic sequences (both photon orientations, both loop
orientations).  Photon propagator 1/(k^2 + kh^2) included in the reported numbers.

(a) Ward identities pointwise in K: contracting any external polarization with its momentum gives zero for the
    sum of sequences, separately for EE and cc, at kh = 0 and kh != 0 (relative to the largest single sequence)
(b) the uncontracted amplitude is nonzero (so (a) is not trivial), and so are the single sequences' WI defects
(c) quadrature convergence (order 3 vs 5)
usage: python3 -I t2_ward.py [order ...]
"""
import os
import sys
import json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import tf7_eval as EV
import gen_form as GF

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)


orders = [int(a) for a in sys.argv[1:]] or [3, 5]
rng = np.random.default_rng(1)
p1 = np.array([0.3, -0.5, 0.2, 0.4]); p2 = np.array([-0.6, 0.1, 0.35, -0.2])
p = np.array([p1, p2, -p1 - p2])
k = np.array([0.45, 0.25, -0.3, 0.6])
ep = rng.normal(size=(3, 4))
pols = {'Gam': ep}
for leg in range(3):
    E = ep.copy(); E[leg] = p[leg]
    pols[f'WI{leg + 1}'] = E
labels = list(pols)
seqs = GF.sequences()
out = {}
if os.environ.get('T2_REANALYZE'):
    d = np.load(os.path.join(HERE, 't2_ward.npy'), allow_pickle=True).item()
    out = {eval(kk): v for kk, v in d.items()}
for kh2 in ((0.7, 0.0) if not out else ()):
    K2 = k @ k + kh2
    for order in orders:
        for typ in ('EE', 'cc'):
            vals = np.array([EV.F_seq(typ, s, k, kh2, p, [pols[l] for l in labels], order=order) for s in seqs]) / K2
            out[(kh2, order, typ)] = vals
            tot = vals.sum(0)
            single = np.abs(vals).max(0)
            print(f'kh^2={kh2} order={order} {typ}: ' + '  '.join(f'{l}: sum={tot[i]:+.3e} max|seq|={single[i]:.3e}'
                                                                 for i, l in enumerate(labels)), flush=True)
o3, o = min(orders), max(orders)
for kh2 in (0.7, 0.0):
    for typ in ('EE', 'cc'):
        v5 = out[(kh2, o, typ)]
        v3 = out[(kh2, o3, typ)]
        tot, tot3 = v5.sum(0), v3.sum(0)
        single = np.abs(v5).max(0)
        dG = abs(tot[0] - tot3[0])
        check(f'(b) kh^2={kh2} {typ}: amplitude nonzero', abs(tot[0]) > 1e-2 * single[0], f'|Gam| = {abs(tot[0]):.3e}')
        for i in (1, 2, 3):
            r5, r3 = abs(tot[i]) / single[i], abs(tot3[i]) / single[i]
            # the defect must behave as quadrature error: it falls from order 3 to order 5 (by 2.7x to 70x observed)
            # and is < 2.5e-3 of the largest single sequence at order 5
            ok = r5 < 0.5 * r3 and r5 < 2.5e-3
            check(f'(a) kh^2={kh2} {typ}: WI leg {i} pointwise in K', ok,
                  f'|sum|/max|seq| = {r3:.1e} (order {o3}) -> {r5:.1e} (order {o});  |Gam_{o}-Gam_{o3}| = {dG:.1e}')
        check(f'(c) kh^2={kh2} {typ}: amplitude converging (order {o3} -> {o} change < 10%)', dG < 0.1 * abs(tot[0]),
              f'{tot3[0]:.6e} vs {tot[0]:.6e}')
if not os.environ.get('T2_REANALYZE'):
    np.save(os.path.join(HERE, 't2_ward.npy'), {str(kk): v for kk, v in out.items()}, allow_pickle=True)
print('\nall passed' if not fails else f'\nFAILED: {fails}')
sys.exit(1 if fails else 0)
