"""refF8 / r2: simple-G consistent anomaly of the 4D proper-time functional (= the rule at equal widths), referee's own
convention bookkeeping (derived in the report, not copied from q4):
  Gamma = sum_N (-1)^{N+1}/N Tr (S V)^N,  V = -i A-slash P_+,  delta A = d alpha - i[A, alpha].
  Per ordered colour trace (all momenta incoming, alpha at slot 1):
    order A^2 alpha:  D3 = -k1.A3(1,2,3)
    order A^3 alpha:  D4 = -i k1.A4(1,2,3,4) + A3(4+1, 2, 3) - A3(1+2, 3, 4)
  Bardeen-Zumino (descent, D = d - iA):  G = kappa eps tr(alpha d(A dA - (i/2) A^3)) gives, per ordered trace,
    D3 = kappa eps^{mu nu rho sigma} k1_mu k3_rho  (nu: leg 2, sigma: leg 3)
    D4 = -(kappa/2) eps^{mu nu rho sigma} k1_mu   (nu, rho, sigma: legs 2, 3, 4)
  Test: fit kappa from D3, then D4 / (-(kappa/2) eps k1) = 1, on two new momentum sets and all 6 orderings of legs 2-4.
  Also: the G x U(1) mixed G-anomaly A A B alpha at equal widths = symmetric BZ (-(kappa/2) y eps^{mu B b c} k1_mu).
"""
import os, sys, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rf8_common import Amp, EPS

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

OB = int(sys.argv[1]) if len(sys.argv) > 1 else 10
box = Amp(4, OB); tri = Amp(3, 30)
kP = np.array([[0.42, -0.13, 0.27, -0.35], [-0.21, 0.48, 0.05, 0.17], [0.11, -0.29, -0.44, 0.23]]); kP = np.vstack([kP, -kP.sum(0)])
kR = np.array([[-0.37, 0.22, 0.31, 0.08], [0.15, -0.41, 0.26, -0.33], [0.29, 0.18, -0.12, 0.45]]); kR = np.vstack([kR, -kR.sum(0)])

# kappa from the triangle (one orientation), two triangle momentum sets
kap = []
for kt in (np.array([kP[0], kP[1], kP[2] + kP[3]]), np.array([kR[0] + kR[1], kR[2], kR[3]])):
    A3 = tri(kt)
    D3 = -np.tensordot(kt[0], A3, axes=([0], [0]))
    E = np.einsum('mnrs,m,r->ns', EPS, kt[0], kt[2])
    c = np.sum(D3 * E) / np.sum(E * E)
    kap.append(c)
    print(f'   D3 fit: kappa = {c:.10f}, resid {np.linalg.norm(D3 - c * E) / np.linalg.norm(c * E):.1e}; kappa/(i/12pi^2) = {c / (1j / (12 * np.pi**2)):.8f}')
kappa = kap[0]
check('(a) kappa independent of momenta (local A^2 alpha anomaly)', abs(kap[0] - kap[1]) < 1e-8 * abs(kap[0]))

def D4(k4):
    A4 = box(k4)
    t1 = -1j * np.tensordot(k4[0], A4, axes=([0], [0]))                       # (nu2, nu3, nu4)
    Ta = tri(np.array([k4[3] + k4[0], k4[1], k4[2]]))                          # indices (mu4, mu2, mu3)
    Ta = np.transpose(Ta, (1, 2, 0))
    Tb = tri(np.array([k4[0] + k4[1], k4[2], k4[3]]))                          # (mu2, mu3, mu4)
    return t1 + Ta - Tb, np.abs(t1).max()

for lab, k4 in (('P', kP), ('R', kR)):
    worst = 0; rat = []
    t0 = time.time()
    for perm in itertools.permutations((1, 2, 3)):
        kk = k4[[0] + list(perm)]
        D, sz = D4(kk)
        pred = -(kappa / 2) * np.einsum('mnrs,m->nrs', EPS, kk[0])
        c = np.sum(D * pred) / np.sum(pred * pred)
        res = np.linalg.norm(D - c * pred) / np.linalg.norm(pred)
        rat.append(c); worst = max(worst, res)
    rat = np.array(rat)
    check(f'(b)[{lab}] A^3 alpha defect = -(kappa/2) eps k1 for all 6 orderings (Bardeen-Zumino 1/2)',
          np.abs(rat - 1).max() < 2e-5 and worst < 2e-5,
          f'ratios {np.round(rat.real, 7)}, max |Im| {np.abs(rat.imag).max():.1e}, resid {worst:.1e}, |-ik1.A4| = {sz:.3e} ({time.time()-t0:.0f}s)')

# (c) G x U(1) at equal widths: sum over the 3 positions of B
for lab, k4 in (('P', kP),):
    # legs: alpha (0), b (1), c (2), B (3); orderings with alpha first: (a,b,c,B), (a,B,b,c), (a,b,B,c)
    tot = 0
    for order in ((0, 1, 2, 3), (0, 3, 1, 2), (0, 1, 3, 2)):
        D, _ = D4(k4[list(order)])
        inv = np.argsort(order[1:])            # bring indices to (b, c, B)
        tot = tot + np.transpose(D, inv)
    # tot indices (b, c, B); prediction -(kappa/2) eps^{mu B b c} k1_mu
    pred = -(kappa / 2) * np.einsum('mBbc,m->bcB', EPS, k4[0])
    c = np.sum(tot * pred) / np.sum(pred * pred)
    check(f'(c)[{lab}] mixed G-anomaly A A B alpha of the equal-width (4D symmetric) functional = symmetric BZ',
          abs(c - 1) < 2e-5, f'ratio {c:.7f}, resid {np.linalg.norm(tot - c * pred) / np.linalg.norm(pred):.1e}')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
