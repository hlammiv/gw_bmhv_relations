"""o3: several species (charges Y_i, profiles w_i), one bulk leg; folding the bulk leg over d^n khat, n -> 0.

Uses the closed form validated in o2:  k1.Gamma_i = C_cov Y_i^3 F(khat^2/2w_i, w_i; k),  F = 2 int d^2x Delta I0(Delta).
(a) anomaly-free charges (one SM generation, right-handed-equivalent hypercharges, sum Y^3 = 0) with species-dependent
    w_i: at fixed khat != 0 the 4D divergence sum_i Y_i^3 F_i is NOT zero (it is cancelled by the transverse current,
    o2 check (8), per species); at khat -> 0 it vanishes.
(b) fold of the bulk leg with a tree exchange to an external zero mode (profile w_ext):
       R(n) = int d^n khat W(khat) sum_i Y_i^3 F_i(khat) / int d^n khat W(khat),  W = exp(-khat^2/4w_ext)/(k1^2+khat^2)
    endpoint sampling: R(n) -> sum_i Y_i^3 F_i(0) = sum_i Y_i^3 as n -> 0+; anomaly-free: R(n) = O(n).
    single species: R(n) -> 1 (covariant anomaly carried to the 4D exchange).
(c) common w: sum_i Y_i^3 F_i = 0 identically (integrand-level cancellation).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from tf4_common import S_closed, simplex_rule

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)

XN, XW = simplex_rule(20)
U = np.arange(-32, 32, 0.04)
TT = np.exp(U)
du = U[1] - U[0]

k2 = 0.3 * np.array([0.3, -0.5, 0.2, 0.7])
k3 = 0.3 * np.array([-0.4, 0.1, 0.6, -0.2])
k1 = -k2 - k3
r = np.array([-k1, k3, np.zeros(4)])
R = XN @ r
Delta = np.maximum(XN @ np.einsum('ia,ia->i', r, r) - np.einsum('na,na->n', R, R), 1e-300)
E = np.exp(-np.outer(Delta, TT))


def F(khat, w):
    lam = khat**2 / (2 * w)
    I0 = (E * (S_closed(TT, lam, w) * TT)).sum(1) * du
    return 2 * np.sum(XW * Delta * I0)

check('F(khat->0) = 1', abs(F(1e-6, 1.0) - 1) < 1e-6, f'{F(1e-6, 1.0):.9f}')

# one SM generation, all as right-handed Weyl: Q^c-type conjugation handled by sign of Y
species = [('Q', 6, -1 / 6, 0.7), ('u', 3, 2 / 3, 1.3), ('d', 3, -1 / 3, 0.9), ('L', 2, 1 / 2, 1.6), ('e', 1, -1.0, 0.5)]
sY3 = sum(m * Y**3 for _, m, Y, _ in species)
check('anomaly-free: sum Y^3 = 0', abs(sY3) < 1e-14, f'{sY3:.1e}')

print('\n(a) 4D divergence of the anomaly-free sum at fixed khat (units C_cov):')
for kh in (0.0, 0.3, 0.7, 1.2, 2.0):
    tot = sum(m * Y**3 * F(max(kh, 1e-8), w) for _, m, Y, w in species)
    lowk = sum(m * Y**3 * np.exp(-kh**2 / (4 * w)) for _, m, Y, w in species)
    print(f'   khat = {kh:4.2f}:  sum Y^3 F_i = {tot:+.6e}   (low-momentum form sum Y^3 e^(-khat^2/4w_i) = {lowk:+.6e})')
    if kh == 0.0:
        check('(a) khat -> 0: anomaly-free sum vanishes', abs(tot) < 1e-7)
    if kh == 0.7:
        check('(a) khat != 0: sum nonzero (compensated by transverse current)', abs(tot) > 1e-3)

# (c) common w
tot_c = sum(m * Y**3 * F(0.7, 1.0) for _, m, Y, _ in species)
check('(c) common w: sum vanishes at khat != 0', abs(tot_c) < 1e-12, f'{tot_c:.1e}')

# (b) fold over d^n khat (radial measure khat^{n-1}; angular factor cancels in the ratio)
w_ext = 1.0
k1sq = k1 @ k1
kgrid = np.concatenate([np.geomspace(1e-7, 1e-2, 60), np.linspace(1e-2, 12, 500)[1:]])
Fs_free = np.array([sum(m * Y**3 * F(k, w) for _, m, Y, w in species) for k in kgrid])
Fs_one = np.array([F(k, 1.0) for k in kgrid])
from scipy.interpolate import CubicSpline
splA = CubicSpline(np.log(kgrid), Fs_free)
splB = CubicSpline(np.log(kgrid), Fs_one)
def Wt(k):
    return np.exp(-k**2 / (4 * w_ext)) / (k1sq + k**2)
def fold(n, g):
    # int_0^inf dk k^{n-1} W(k) g(k), split at 1e-7 (g ~ g(0) below)
    lo = g(1e-7) * Wt(0.0) * (1e-7)**n / n
    hi = quad(lambda t: np.exp(n * t) * Wt(np.exp(t)) * g(np.exp(t)), np.log(1e-7), np.log(12.0), limit=500)[0]
    return lo + hi
print('\n(b) folded 4D divergence R(n) (units C_cov x tree):')
Rfree, Rone = [], []
for n in (0.4, 0.2, 0.1, 0.05, 0.025):
    den = fold(n, lambda k: 1.0)
    a = fold(n, lambda k: splA(np.log(k)) if k > 1e-7 else 0.0) / den
    b = fold(n, lambda k: splB(np.log(k)) if k > 1e-7 else 1.0) / den
    Rfree.append(a); Rone.append(b)
    print(f'   n = {n:5.3f}:  anomaly-free R = {a:+.6e} (R/n = {a/n:+.5f});  single species R = {b:.6f} ((1-R)/n = {(1-b)/n:.5f})')
check('(b) anomaly-free: R(n)/n tends to a constant (R = O(n))', abs(Rfree[-1] / 0.025 - Rfree[-2] / 0.05) < 0.05 * abs(Rfree[-1] / 0.025) + 1e-3)
check('(b) single species: R(n) -> 1', abs(Rone[-1] - 1) < 0.1 and abs(1 - Rone[-1]) < abs(1 - Rone[-2]))

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
