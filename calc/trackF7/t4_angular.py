"""WITHDRAWN after referee refF9 (derivation/trackF/referee_report_twoloop_odd.md): the barycentric+Duffy rule
does not resolve the soft-fermion layer a ~ p^2/K^2 at large |K| (wrong at O(1) already at |K| = 4); use
calc/refF9/r4_tail.py (layer-resolving rule).  Kept for the record; not run by run_all.sh.

t4: is the |K|^-4 tail of the summed two-loop odd K-integrand zero after the angular average?

t3 shows that, along a fixed direction of K = (k, kh), the summed integrand falls only like |K|^-4 (no pointwise
cancellation of the self-energy and vertex subdivergence tails).  Argument (note Sec. 5): the |K|^-4 coefficient
is the soft one-loop triangle with a direction-dependent, gauge-covariant deformation of kinetic term and vertex
(Lambda = -dSigma/dp pointwise), of degree 2 in the unit vector Khat.  Its average over S^{3+n} is isotropic, i.e. a
field rescaling, whose insertions cancel (N - N).  Test at n = 1 (S^4 in (k, kh)): the cross-polytope {+-e_i} is a
spherical 3-design, so it averages a degree-2 coefficient exactly.  kh enters only via kh^2, so +-e_5 is one point
with weight 2/10.
usage: python3 -I t4_angular.py [order] [lam]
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


order = int(sys.argv[1]) if len(sys.argv) > 1 else 4
lam = float(sys.argv[2]) if len(sys.argv) > 2 else 8.0
rng = np.random.default_rng(1)
p1 = np.array([0.3, -0.5, 0.2, 0.4]); p2 = np.array([-0.6, 0.1, 0.35, -0.2])
p = np.array([p1, p2, -p1 - p2])
ep = rng.normal(size=(3, 4))
seqs = GF.sequences()
pts = []
for i in range(4):
    for sgn in (1, -1):
        k = np.zeros(4); k[i] = sgn * lam
        pts.append((k, 0.0, 0.1))
pts.append((np.zeros(4), lam**2, 0.2))
vals = []
for k, kh2, wgt in pts:
    K2 = k @ k + kh2
    v = {typ: sum(EV.F_seq(typ, s, k, kh2, p, [ep], order=order)[0] for s in seqs) / K2 * lam**4 for typ in ('EE', 'cc')}
    vals.append(v['EE'] + v['cc'])
    print(f'k={k} kh^2={kh2}: lam^4 F_EE = {v["EE"]:+.6e}  lam^4 F_cc = {v["cc"]:+.6e}  sum = {vals[-1]:+.6e}', flush=True)
vals = np.array(vals)
w = np.array([q[2] for q in pts])
a = (w * vals).sum()
m = (w * np.abs(vals)).sum()
print(f'cross-polytope average of lam^4 (F_EE + F_cc) = {a:+.6e};  weighted mean |.| = {m:.6e};  ratio {abs(a) / m:.3f}')
check('the |K|^-4 tail averages to (near) zero over directions (EE + cc)', abs(a) < 0.1 * m, f'ratio {abs(a) / m:.3f}')
print('\nall passed' if not fails else f'\nFAILED: {fails}')
sys.exit(1 if fails else 0)
