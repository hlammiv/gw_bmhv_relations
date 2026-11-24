"""WITHDRAWN after referee refF9 (derivation/trackF/referee_report_twoloop_odd.md): the barycentric+Duffy rule
does not resolve the soft-fermion layer a ~ p^2/K^2 at large |K| (wrong at O(1) already at |K| = 4); use
calc/refF9/r4_tail.py (layer-resolving rule).  Kept for the record; not run by run_all.sh.

t3: large-K behaviour of the K-integrand of the two-loop gamma5-odd three-photon function of theory B
(external legs at khat_e = 0, Feynman gauge, photon propagator included).  K = lam_s (k0, kh0).

Power counting: the subgraph classes
   SE (both photon ends adjacent: the photon arc contains no external vertex) and
   V  (the photon arc contains one external vertex)
each fall like |K|^{-4} (log divergent in d^{4+n}K: the 1/n subdivergence poles of self-energy and vertex
subgraphs).  Result: along a fixed direction their sum ALSO falls like |K|^{-4}; the coefficient is the soft
triangle with a direction-dependent deformation, which cancels only after the angular average (t4_angular.py).  Printed: lam_s^4 x F for both classes and
the total, for EE and cc, plus fitted local exponents.
usage: python3 -I t3_largeK.py [order]
"""
import os
import sys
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


order = int(sys.argv[1]) if len(sys.argv) > 1 else 5
rng = np.random.default_rng(1)
p1 = np.array([0.3, -0.5, 0.2, 0.4]); p2 = np.array([-0.6, 0.1, 0.35, -0.2])
p = np.array([p1, p2, -p1 - p2])
ep = rng.normal(size=(3, 4))
k0 = np.array([0.45, 0.25, -0.3, 0.6]); kh0 = 0.7
seqs = GF.sequences()
scales = [1.0, 2.0, 4.0, 8.0, 16.0]
res = {}
for ls in scales:
    k = ls * k0
    kh2 = (ls * kh0)**2
    K2 = k @ k + kh2
    for typ in ('EE', 'cc'):
        v = {s: EV.F_seq(typ, s, k, kh2, p, [ep], order=order)[0] / K2 for s in seqs}
        se = sum(val for s, val in v.items() if EV.classify(s) == 'SE')
        vv = sum(val for s, val in v.items() if EV.classify(s) == 'V')
        res[(ls, typ)] = (se, vv, se + vv)
        print(f'lam={ls:5.1f} {typ}: lam^4 SE = {ls**4 * se:+.6e}   lam^4 V = {ls**4 * vv:+.6e}   '
              f'lam^4 total = {ls**4 * (se + vv):+.6e}', flush=True)
for typ in ('EE', 'cc'):
    se = np.array([res[(l, typ)][0] for l in scales])
    tot = np.array([res[(l, typ)][2] for l in scales])
    ex_se = np.log(np.abs(se[1:] / se[:-1])) / np.log(2.0)
    ex_tot = np.log(np.abs(tot[1:] / tot[:-1])) / np.log(2.0)
    print(f'{typ}: local exponents SE: ' + ', '.join(f'{e:+.3f}' for e in ex_se) +
          ';  total: ' + ', '.join(f'{e:+.3f}' for e in ex_tot))
    # reliable window: lam = 2 -> 4.  For lam >= 8 the order-5 rule loses the thin soft-fermion layer (even the
    # log-divergent classes then 'fall faster', which they cannot); those exponents are printed but not used.
    check(f'{typ}: SE class ~ |K|^-4 (lam 2 -> 4)', abs(ex_se[1] + 4) < 0.15, f'{ex_se[1]:+.3f}')
    # finding (first run): there is NO pointwise cancellation; the summed integrand also falls like |K|^-4 along a
    # fixed direction.  The cancellation of the 1/n poles needs the angular average (t4_angular.py).
    check(f'{typ}: total ~ |K|^-4 along a fixed direction (no pointwise cancellation)', abs(ex_tot[1] + 4) < 0.5,
          f'{ex_tot[1]:+.3f} (lam 2 -> 4)')
print('\nall passed' if not fails else f'\nFAILED: {fails}')
sys.exit(1 if fails else 0)
