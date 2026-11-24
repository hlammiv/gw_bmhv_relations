"""u3: the one-loop odd triangle as a SUBGRAPH with internal bulk legs, n -> 0  (item (c) of J1).

(c1) One internal bulk leg (leg 1: K = (k1, khat)), two external 4D legs.  At every khat:
        K_M Gamma^M = k1.Gamma + khat.U = 0,   k2.Gamma = k3.Gamma = 0,   U^a = -khat^a (k1.Gamma)/khat^2,
     so the bulk gauge parameter drops out of any graph in which the triangle hangs on one bulk photon.
     Fold with a bulk propagator ending on a zero-mode line (weight W = e^{-kappa/4w_ext}/(k1^2 + kappa), kappa = khat^2):
        <f>_n = (1/Gamma(n/2)) int_0^inf dkappa kappa^{n/2-1} f(kappa)       [= int d^n khat / pi^{n/2}]
        k1^2 <Gamma W>_n  ->  Gamma_PT + L,   L = C eps^{mu nu rho sigma}(k2 - k3)_sigma,   deviation O(n).
(c2) Two triangles joined by one bulk photon (two-loop 1PR four-photon function), Feynman gauge delta_MN/K^2,
     forward kinematics (second triangle = first with all momenta reversed):
        X(kappa) = [Gamma1^mu Gamma2^mu + U1 U2]/(k1^2 + kappa),     U1 U2 = (k1.Gamma1)(k1.Gamma2)/kappa.
     The U U term is IR-singular in transverse space (1/khat^2: the long-range inflow current); its d^n khat integral
     exists for n > 2 and is continued to n -> 0, where it gives  -(k1.Gamma1)(k1.Gamma2)/k1^4:
        <X>_n -> (Gamma_PT + L)^mu [delta_mu_nu - k1_mu k1_nu/k1^2] (Gamma_PT + L)^nu / k1^2      (4D TRANSVERSE exchange).
     Anomaly-free species sum with unequal omega_i: both terms are O(n) (no continuation needed: the 1/kappa
     singularity cancels).
(c3) Two internal bulk legs (1PI two-loop vertex / three-loop graphs): near khat -> 0 the triangle is
     Gamma_PT + L(w), w_i = khat_i.Khat/Khat^2.  For photon propagators 1/(a_i + khat_i^2) (a_i = 4D virtualities)
        E_n[w_1] = int dalpha_1 dalpha_2 (alpha_1 alpha_2)^{-n/2} e^{-alpha_1 a - alpha_2 b} alpha_2/(alpha_1+alpha_2) / (same without ratio)
     (Gaussian regression under the Schwinger mixture); n -> 0:  w_1(a, b) = a b [ln(b/a) - (b - a)/b]/(b - a)^2,
     a NON-POLYNOMIAL function of the 4D virtualities.  Checked here at n = 1 against a direct principal-value integral.
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from scipy.integrate import quad, dblquad
from scipy.interpolate import CubicSpline
from scipy.special import gamma as Gfun
from tf10_common import tri_sum, EPS, coef, epskk

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

C = 1j / (12 * np.pi**2)
ORDER = 18
QUICK = bool(os.environ.get('F10_QUICK'))
if QUICK:
    import tf10_common as tc; ORDER = 5; tc.TSUB = 8
k2 = 0.6 * np.array([0.3, -0.5, 0.2, 0.7]); k3 = 0.6 * np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
ks = [k1, k2, k3]; a1 = k1 @ k1
KAP = np.concatenate([np.geomspace(1e-9, 1e-2, 22), np.geomspace(1e-2, 60.0, 30)[1:]])
species = [('Q', 6, -1 / 6, 0.7), ('u', 3, 2 / 3, 1.3), ('d', 3, -1 / 3, 0.9), ('L', 2, 1 / 2, 1.6), ('e', 1, -1.0, 0.5)]

t0 = time.time()
G0 = tri_sum(ks, np.zeros((3, 1)), 1.0, order=ORDER)
Lpred = C * np.einsum('mxys,s->mxy', EPS, k2 - k3)


def scan(w):
    Gs, Us = [], []
    for kap in KAP:
        G, U = tri_sum(ks, np.array([[np.sqrt(kap)], [0.0], [0.0]]), w, order=ORDER, U_leg=1)
        Gs.append(G); Us.append(U[0])
    return np.array(Gs), np.array(Us)

G1, U1 = scan(1.0)
print(f'scan omega = 1: {time.time()-t0:.0f}s', flush=True)

# ---------------------------------------------------------------- (c1) pointwise identities
kG = np.einsum('m,nmxy->nxy', k1, G1)
sq = np.sqrt(KAP)[:, None, None]
dev_bulk = np.abs(kG + sq * U1).max(axis=(1, 2)) / np.abs(kG).max(axis=(1, 2))
dev_23 = np.maximum(np.abs(np.einsum('x,nmxy->nmy', k2, G1)).max(axis=(1, 2)), np.abs(np.einsum('y,nmxy->nmx', k3, G1)).max(axis=(1, 2))) \
    / np.abs(G1).max(axis=(1, 2, 3))
sel = KAP <= 20.0          # beyond, the amplitude is exponentially small (F = 2e-4 at kappa = 30) and rounding dominates
check('(c1) bulk WI k1.Gamma + khat.U = 0 at every khat (kappa <= 20)', dev_bulk[sel].max() < 1e-7,
      f'max rel dev {dev_bulk[sel].max():.1e}  (all kappa up to 60: {dev_bulk.max():.1e})')
print('    (info) per-kappa rel dev (bulk, 4D): ' + ', '.join(f'{k:.0e}: {a:.0e}/{b:.0e}' for k, a, b in list(zip(KAP, dev_bulk, dev_23))[::4]))
check('(c1) 4D WIs k2.Gamma = k3.Gamma = 0 at every khat (kappa <= 20)', dev_23[sel].max() < 1e-7,
      f'{dev_23[sel].max():.1e}  (all kappa up to 60: {dev_23.max():.1e})')
F = np.array([coef(x, k2, k3)[0] for x in kG]) / (3 * C)
print('    F(kappa) = k1.Gamma/(3C eps k2 k3):  ' + ', '.join(f'{k:.0e}: {f.real:.6f}' for k, f in list(zip(KAP, F))[::8]))
dL = np.abs(G1[0] - G0 - Lpred).max() / np.abs(Lpred).max()
check('(c1) khat -> 0: Gamma -> Gamma_PT + L (anomaly (3,0,0) C: all on the internal leg)', dL < 1e-6 and abs(F[0] - 1) < 1e-6,
      f'|Gamma(1e-9) - Gamma_PT - L|/|L| = {dL:.1e}, F = {F[0].real:.8f}')

lk = np.log(KAP)
def spl(arr):
    return CubicSpline(lk, arr, axis=0)

def fold(n, f, p=0.0, lo=None, i0=0):
    """(1/Gamma(n/2)) int dkappa kappa^{n/2-1-p} f(kappa): trapezoid in log kappa on [KAP[i0], KAP[-1]] plus the piece
    below KAP[i0]: by default f = const there (needs n/2 > p); lo = analytic value of that piece if given."""
    s = n / 2 - p
    if lo is None:
        lo = f(lk[i0]) * KAP[i0]**s / s
    xs = np.linspace(lk[i0], lk[-1], 6001)
    vals = np.array([np.exp(s * x) * f(x) for x in xs])
    hi = np.trapezoid(vals, xs, axis=0)
    return (lo + hi) / Gfun(n / 2)

w_ext = 1.0
W = np.exp(-KAP / (4 * w_ext)) / (a1 + KAP)
sGW = spl(G1 * W[:, None, None, None])
target = G0 + Lpred
print('\n(c1) fold with a zero-mode line:  |a1 <Gamma W>_n - (Gamma_PT + L)| / |Gamma_PT + L|')
ns = (0.4, 0.2, 0.1, 0.05, 0.025)
devs = []
for n in ns:
    v = a1 * fold(n, sGW)
    devs.append(np.abs(v - target).max() / np.abs(target).max())
    print(f'    n = {n:5.3f}: {devs[-1]:.5e}   (/n = {devs[-1]/n:.4f})')
check('(c1) folded triangle -> Gamma_PT + L, deviation O(n)', devs[-1] < 0.02 and abs(devs[-1] / ns[-1] - devs[-2] / ns[-2]) < 0.1 * devs[-1] / ns[-1])

# ---------------------------------------------------------------- (c2) two triangles, one bulk photon
# forward kinematics: Gamma2 = -Gamma1, U2 = -U1 (odd in the 4D momenta; khat -> -khat flips U)
G2c, U2c = tri_sum([-k1, -k2, -k3], np.array([[-np.sqrt(KAP[30])], [0.0], [0.0]]), 1.0, order=ORDER, U_leg=1)   # kappa ~ 0.1
check('(c2) reversed triangle: Gamma2 = -Gamma1, U2 = -U1', np.abs(G2c + G1[30]).max() < 1e-10 * np.abs(G1[30]).max()
      and np.abs(U2c[0] + U1[30]).max() < 1e-10 * np.abs(U1[30]).max())
UU = -np.einsum('nxy,nst->nxyst', U1, U1)
kk = -np.einsum('nxy,nst->nxyst', kG, kG) / KAP[:, None, None, None, None]
check('(c2) U1 U2 = (k1.Gamma1)(k1.Gamma2)/khat^2 pointwise (kappa <= 20)', np.abs(UU - kk)[sel].max() / np.abs(kk)[sel].max() < 1e-7,
      f'{np.abs(UU - kk)[sel].max()/np.abs(kk)[sel].max():.1e}')
prop = 1.0 / (a1 + KAP)
GG = -np.einsum('nmxy,nmst->nxyst', G1, G1) * prop[:, None, None, None, None]
h = -np.einsum('nxy,nst->nxyst', kG, kG) * prop[:, None, None, None, None]         # U U / (a1 + kappa) = h / kappa
T0 = target
kT = np.einsum('m,mxy->xy', k1, T0)
h0T = -np.einsum('xy,st->xyst', kT, kT) / a1                                        # h(0+) from Gamma_PT + L
h0 = h[0] * (a1 + KAP[0]) / a1                                                      # h(0+) from the scan itself
check('(c2) h(0+) from the scan = from Gamma_PT + L', np.abs(h0 - h0T).max() / np.abs(h0T).max() < 1e-6,
      f'{np.abs(h0 - h0T).max()/np.abs(h0T).max():.1e}')
sGG = spl(GG)
# dh is built with the scan's own h(0+): the kappa-independent quadrature error of the triangle then cancels
dh = h - h0[None] * (a1 / (a1 + KAP))[:, None, None, None, None]                    # = kappa (A ln kappa + B) + ...
# small-kappa form: F = 1 + c_F kappa ln kappa + O(kappa), c_F = (k1^2+k2^2+k3^2)/(48 w^2)  (from
# int dT Delta e^{-T Delta - b/T} = 2 sqrt(b Delta) K_1(2 sqrt(b Delta)), b = kappa/4w^2, and 2 int d^2x Delta = sum k^2/12)
cF = (k1 @ k1 + k2 @ k2 + k3 @ k3) / 48.0
iref = np.unravel_index(np.argmax(np.abs(h0)), h0.shape)
fsel = (KAP >= 0.9e-6) & (KAP <= 3e-3)
yy = (dh[fsel][(slice(None),) + iref] / KAP[fsel] / h0[iref]).real
# model y = A ln kappa + B + kappa (A2 ln^2 kappa + B2 ln kappa)
xx = lk[fsel]; kq = KAP[fsel]
M = np.vstack([xx, np.ones_like(xx), kq * xx**2, kq * xx]).T
cf = np.linalg.lstsq(M, yy, rcond=None)[0]
Afit, Bfit = cf[0], cf[1]
check('(c2) (k1.Gamma)^2 = (3C eps k k)^2 [1 + 2 c_F kappa ln kappa + O(kappa)], c_F = sum k_i^2/(48 w^2)',
      abs(Afit / (2 * cF) - 1) < 2e-2, f'fitted log coefficient / (2 c_F) = {Afit/(2*cF):.5f}  (2 c_F = {2*cF:.6f}, B = {Bfit:.5f})')
Aten = 2 * cF * h0; Bten = Bfit * h0                      # tensor structure of dh at small kappa is that of h0
sH = spl(dh / KAP[:, None, None, None, None])
lim_GG = -np.einsum('mxy,mst->xyst', T0, T0) / a1
lim_UU = -h0 / a1                                          # = +(k1.T)(k1.T)/a1^2: completes the transverse projector
lim = lim_GG + lim_UU
from scipy.special import digamma
print('\n(c2) single (anomalous) species: exchange <X>_n = <GG>_n + <UU>_n;  P_T-limit = (Gamma_PT+L).P_T.(Gamma_PT+L)/k1^2')
rows = []
for n in ns:
    s_ = n / 2
    vGG = fold(n, sGG)
    i0 = int(np.argmax(KAP >= 1e-6))
    tail = KAP[i0]**s_ * ((Aten * lk[i0] + Bten) / s_ - Aten / s_**2)                 # int_0^k0 kappa^{s-1} (A ln kappa + B)
    vUU = h0 * (-(a1**(s_ - 1)) * np.pi / np.sin(np.pi * s_)) / Gfun(s_) + fold(n, sH, p=0.0, lo=tail, i0=i0)
    rows.append((n, vGG, vUU))
    print(f'    n = {n:5.3f}: |<GG>_n - lim_GG|/|lim_GG| = {np.abs(vGG-lim_GG).max()/np.abs(lim_GG).max():.3e};  '
          f'<UU>_n/lim_UU [ref. comp.] = {(vUU[iref]/lim_UU[iref]).real:+.4f};  '
          f'[<UU>_n - lim_UU - 2 c_F h0 psi(n/2)]/lim_UU = {((vUU[iref]-lim_UU[iref]-Aten[iref]*digamma(s_))/lim_UU[iref]).real:+.5f}')
dGG = [np.abs(v - lim_GG).max() / np.abs(lim_GG).max() for _, v, _ in rows]
check('(c2) 4D-polarization exchange -> (Gamma_PT+L)(Gamma_PT+L)/k1^2, deviation O(n)', dGG[-1] < 0.05 and abs(dGG[-1] / ns[-1] - dGG[-2] / ns[-2]) < 0.15 * dGG[-1] / ns[-1])
res = [((v[iref] - lim_UU[iref] - Aten[iref] * digamma(n / 2)) / lim_UU[iref]).real for n, _, v in rows]
check('(c2) transverse-polarization exchange = -(k.G)(k.G)/k^4 [completes P_T] + 2 c_F h0 psi(n/2) [1/n POLE, nonlocal] + const + O(n)',
      abs(res[-1] - res[-2]) < 0.2 * abs(res[-1] - res[0]) + 2e-3, 'remainder after removing both: ' + ', '.join(f'{x:+.5f}' for x in res))
pole = -4 * cF * h0[iref] / lim_UU[iref]
print(f'    pole: <UU>_n ~ -(4 c_F/n) h0 = ({pole.real:+.4f}/n) x lim_UU;  c_F = {cF:.5f} (omega = 1);  it is proportional to (sum Y^3)^2,'
      ' to (k1^2+k2^2+k3^2)/omega^2 and to 1/k1^2: not a local counterterm')
ktr = np.abs(np.einsum('x,xyst->yst', k2, lim)).max() / np.abs(lim).max()
ktr1 = np.abs(np.einsum('m,mxy->xy', k1, T0 - np.einsum('m,xy->mxy', k1, kT) / a1)).max() / np.abs(kT).max()
check('(c2) the P_T limit is conserved on the external legs; P_T (Gamma_PT + L) is transverse on the internal one', ktr < 1e-6 and ktr1 < 1e-10, f'{ktr:.1e}, {ktr1:.1e}')
print(f'    (info) longitudinal part removed: |lim_UU|/|lim_GG| = {np.abs(lim_UU).max()/np.abs(lim_GG).max():.4f}')

# anomaly-free species sum with unequal omega
t0 = time.time()
Gsum = 0; Usum = 0
for _, m, Y, w in species:
    Gw, Uw = (G1, U1) if w == 1.0 else scan(w)
    Gsum = Gsum + m * Y**3 * Gw; Usum = Usum + m * Y**3 * Uw
print(f'\nspecies scans: {time.time()-t0:.0f}s')
kGs = np.einsum('m,nmxy->nxy', k1, Gsum)
print('    anomaly-free sum, |sum Y^3 Gamma|/|Gamma_single| at kappa = '
      + ', '.join(f'{KAP[i]:.0e}: {np.abs(Gsum[i]).max()/np.abs(G1[i]).max():.2e}' for i in (0, 12, 21, 30, 40)))
# the transverse amplitude of the sum from the Ward identity (U = -k1.Gamma/khat, checked pointwise above), which avoids
# the 0 x large cancellation at small kappa; below kappa = 1e-6 the sums are below quadrature noise and are dropped
Usum = -kGs / np.sqrt(KAP)[:, None, None]
I0 = int(np.argmax(KAP >= 1e-6))
sGGs = spl(-np.einsum('nmxy,nmst->nxyst', Gsum, Gsum) * prop[:, None, None, None, None])
sUUs = spl(-np.einsum('nxy,nst->nxyst', Usum, Usum) * prop[:, None, None, None, None])
ref = np.abs(lim).max()
print('(c2) anomaly-free species (one SM generation, omega_i = 0.5..1.6) on both triangles: <X>_n / |single-species limit|')
vals = []
for n in ns:
    vG = fold(n, sGGs, lo=0.0, i0=I0); vU = fold(n, sUUs, lo=0.0, i0=I0)
    vals.append(np.abs(vG + vU).max() / ref)
    print(f'    n = {n:5.3f}: {vals[-1]:.4e} (/n = {vals[-1]/n:.5f});  GG part {np.abs(vG).max()/ref:.3e}, UU part {np.abs(vU).max()/ref:.3e}')
check('(c2) anomaly-free: exchange = O(n), no continuation needed, no pole', vals[-1] < vals[0] / 10 and abs(vals[-1] / ns[-1] - vals[-2] / ns[-2]) < 0.05 * vals[-1] / ns[-1])

# ---------------------------------------------------------------- (c3) two internal bulk legs: effective weights
def w1_n0(a, b):
    return 0.5 if abs(a - b) < 1e-12 else a * b * (np.log(b / a) - (b - a) / b) / (b - a)**2

def w1_mix(a, b, n):
    """Schwinger mixture; alpha_1 = s v, alpha_2 = s (1 - v): the s integral is elementary."""
    num = quad(lambda v: (v * (1 - v))**(-n / 2) * (1 - v) * (a * v + b * (1 - v))**(n - 2), 0, 1, limit=200)[0]
    den = quad(lambda v: (v * (1 - v))**(-n / 2) * (a * v + b * (1 - v))**(n - 2), 0, 1, limit=200)[0]
    return num / den

def w1_direct_n1(a, b):
    """n = 1, relative momentum first: int dK (1/K) int dp p /((a + p^2)(b + (K - p)^2)) / (pi^2/sqrt(ab))."""
    def inner(Kk):
        return quad(lambda p: p / ((a + p * p) * (b + (Kk - p)**2)), -np.inf, np.inf, limit=400)[0]
    val = 2 * quad(lambda Kk: inner(Kk) / Kk, 0, np.inf, limit=400)[0]
    return val / (np.pi**2 / np.sqrt(a * b))

print('\n(c3) effective anomaly weight of internal leg 1 (virtualities a = k_1^2, b = k_2^2), w_2 = 1 - w_1, external leg 0:')
worst = 0
for (a, b) in ((1.0, 1.0), (1.0, 3.0), (1.0, 10.0), (0.2, 5.0)):
    d1 = w1_direct_n1(a, b); m1 = w1_mix(a, b, 1.0)
    worst = max(worst, abs(d1 - m1))
    print(f'    b/a = {b/a:6.1f}:  n = 1 direct PV {d1:.7f}, mixture {m1:.7f};  n = 0.5: {w1_mix(a,b,0.5):.7f};  n = 0.1: {w1_mix(a,b,0.1):.7f};'
          f'  n -> 0 closed form {w1_n0(a,b):.7f}')
check('(c3) n = 1: direct principal-value integral = Schwinger-mixture regression formula', worst < 1e-5, f'{worst:.1e}')
check('(c3) mixture formula -> closed form w_1(a,b) as n -> 0', abs(w1_mix(1.0, 10.0, 1e-4) - w1_n0(1.0, 10.0)) < 1e-3,
      f'{w1_mix(1.0, 10.0, 1e-4):.6f} vs {w1_n0(1.0, 10.0):.6f}')
print('    w_1 -> (a/b) ln(b/a) for b >> a: the softer photon carries less of the anomaly; w_1 = 1/2 only at a = b.')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
