"""b1 (Track F9): large-|K| tail of the fixed-K two-loop gamma5-odd function of theory B INCLUDING the n-dependent
part: transverse photon polarizations (cc, proportional to n) and photon momenta with kh != 0 (EE and cc), levels
summed exactly (closed-form arc factors), layer-resolving Feynman-parameter rule (f9_common.layer_rule).

K = lam (cos(theta) e, sin(theta) khat-direction), e in S^3.  The fixed-K function depends on k = lam cos(theta) e and
kh^2 = lam^2 sin^2(theta) only (external kh_e = 0; SO(n) invariance), so the average over S^{3+n} is
     < f >_{S^{3+n}} = int dtheta cos^3(theta) sin^{n-1}(theta) < f >_{e in S^3}(theta) / norm.
We compute < lam^4 Gamma / K^2 >_{e} at fixed theta for 4-direction sets e:
   'cp'  : the cross-polytope +-e_i (Gamma(K) = Gamma(-K): 4 evaluations), a 3-design;
   'h1','h2': the two other cross-polytopes of the 24-cell (rows of two 4x4 Hadamard-type matrices / 2);
   cp + h1 + h2 = the 24-cell, a 5-design of S^3 (exact for polynomials of degree <= 5 in e).
Claim tested: the average tends to 0 like lam^{-2} at every theta, for EE and for cc, while the individual
directions tend to nonzero constants.
usage: python3 -I b1_tail.py lam theta_deg typ[,typ] dirs [g_in n_tau nT w]
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import f9_common as FC

lam = float(sys.argv[1]); th = np.deg2rad(float(sys.argv[2])); types = sys.argv[3].split(','); dset = sys.argv[4]
g_in = int(sys.argv[5]) if len(sys.argv) > 5 else 4
n_tau = int(sys.argv[6]) if len(sys.argv) > 6 else 48
nT = int(sys.argv[7]) if len(sys.argv) > 7 else 64
w = float(sys.argv[8]) if len(sys.argv) > 8 else 1.0
p1 = np.array([0.3, -0.5, 0.2, 0.4]); p2 = np.array([-0.6, 0.1, 0.35, -0.2])
p = np.array([p1, p2, -p1 - p2])
ep = np.random.default_rng(1).normal(size=(3, 4))
H1 = 0.5 * np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]], float)
H2 = 0.5 * np.array([[-1, 1, 1, 1], [1, -1, 1, 1], [1, 1, -1, 1], [1, 1, 1, -1]], float)
DIRS = {'cp': np.eye(4), 'h1': H1, 'h2': H2}[dset]
assert np.allclose(DIRS @ DIRS.T, np.eye(4))
tau_max = 2 * np.log(lam / 0.3) + 14
spec = ('layer', g_in, n_tau, tau_max)
kh2 = (lam * np.sin(th)) ** 2
for typ in types:
    vals = []
    for d in DIRS:
        k = lam * np.cos(th) * d
        cl = {'SE': 0j, 'V': 0j}
        for s in FC.sequences():
            cl[FC.classify(s)] += FC.F_seq(typ, s, k, kh2, p, [ep], w=w, n=1.0, spec=spec, nT=nT)[0]
        sc = lam ** 2            # lam^4 / K^2
        tot = (cl['SE'] + cl['V']) * sc
        vals.append(tot)
        print(f'lam={lam} th={sys.argv[2]} {typ} {dset} dir={d}: SE={cl["SE"] * sc:+.5e} V={cl["V"] * sc:+.5e} '
              f'sum={tot:+.6e}', flush=True)
    vals = np.array(vals)
    print(f'RESULT lam={lam} th={sys.argv[2]} {typ} {dset} g_in={g_in} n_tau={n_tau} nT={nT} w={w}: average = '
          f'{vals.mean().imag:+.5e}  mean|.| = {np.abs(vals).mean():.5e}  ratio = '
          f'{abs(vals.mean()) / np.abs(vals).mean():.5f}  (max |Re| = {np.abs(vals.real).max():.1e})', flush=True)
