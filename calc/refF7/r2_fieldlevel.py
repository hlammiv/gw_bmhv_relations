"""refF7 / r2: field-level prescription, order of limits, Bardeen bookkeeping, non-abelian algebra.

 (a) profile rule with the TRUE amplitude: k̂_i ~ N(0, (eps eps_i)^2 1_n), n = 3, average of the regulated triangle's
     leg anomalies over samples (not of the predicted w): tests the exchange of eps -> 0 with the Gaussian average;
     control variate d = legs/C - 3 w(k̂) per sample; cheap MC of E[w] at n = 1.5, 2, 3
 (b) order of limits with an internal bulk leg: E[w_int](n, eps), closed form f(mu) = mu E_{J~Poi(mu)}[1/(n/2+J)],
     checked by MC; table for n -> 0 vs eps -> 0
 (c) Bardeen bookkeeping: VVA with V at khat = 0 exactly (exact 4D WI on the V legs at finite khat_A), AVV = 6C; AAA;
     3:1; reachable counterterm set for two U(1)'s with d_VVA, d_VAA != 0 is a curve, not the 2-dim Bardeen space
 (d) non-abelian algebra: tr(T^[a T^b T^c T^d]) = 0 (SU(3)); tr(T^[a T^b T^c]) != 0 (so eps f^{abc} A A A B is a
     Bose-allowed box counterterm in G x U(1)); 4D log coefficient of the odd box per colour ordering
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import itertools
from scipy.special import gammaln
from rf7_common import Triangle, legdiv, gam, g5

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

rng = np.random.default_rng(2024)
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
tri = Triangle(order=14, lo=-46.0, hi=36.0, dv=0.06)
Gs, _, _ = tri.full(k1, k2, k3, np.zeros((3, 1)), 1.0)
C = legdiv(Gs, k1, k2, k3)[0][0]

def wmap(v):
    V = v.sum(0)
    return v @ V / (V @ V)

# ---------------------------------------------------------------- (a)
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 150
n = 3
for widths in ((1.0, 0.5, 2.0), (1.0, 1.0, 1.0)):
    for eps in (0.05,):
        legs, dd = [], []
        for _ in range(NS):
            kh = np.array([rng.normal(scale=eps * e, size=n) for e in widths])
            G, _, _ = tri.full(k1, k2, k3, kh, 1.0)
            c = (legdiv(G, k1, k2, k3)[0] / C).real
            legs.append(c); dd.append(c - 3 * wmap(kh))
        legs, dd = np.array(legs), np.array(dd)
        pred = 3 * np.array(widths)**2 / np.sum(np.array(widths)**2)
        m, se = legs.mean(0), legs.std(0) / np.sqrt(NS)
        print(f'   widths {widths}, eps {eps}, {NS} samples: <legs>/C = {np.round(m, 3)} +- {np.round(se, 3)}; pred 3 eps_i^2/sum = {np.round(pred, 4)}')
        print(f'      control variate <legs/C - 3w(khat)> = {np.round(dd.mean(0), 5)} +- {np.round(dd.std(0) / np.sqrt(NS), 5)};  max |d| = {np.abs(dd).max():.2e};'
              f' sum of legs per sample: {np.round(legs.sum(1).mean(), 6)} (spread {legs.sum(1).std():.1e})')
        check(f'(a) widths {widths}: averaged true amplitude has leg anomalies 3 eps_i^2/sum (within 4 se)', np.all(np.abs(m - pred) < 4 * se + 2e-3))
        check(f'(a) widths {widths}: theorem 1 holds sample by sample at eps = {eps} (|d| small)', np.abs(dd).max() < 0.05 * max(1, np.abs(legs).max()))
for nn in (2, 3):
    eps = (1.0, 0.5, 2.0)
    kh = [rng.normal(scale=e, size=(1_000_000, nn)) for e in eps]
    K = sum(kh); K2 = np.einsum('ij,ij->i', K, K)
    est = [np.mean(np.einsum('ij,ij->i', k, K) / K2) for k in kh]
    sd = [np.std(np.einsum('ij,ij->i', k, K) / K2) for k in kh]
    print(f'   n={nn}: E[w] = {np.round(est, 4)} (sample sd of w: {np.round(sd, 2)}; pred {np.round(np.array(eps)**2 / np.sum(np.array(eps)**2), 4)})')

# ---------------------------------------------------------------- (b) order of limits
import mpmath as mp
def f_mu(mu, n):
    """E_g[k.(k+g)/|k+g|^2] for |k|^2 = 2 sigma^2 mu, g ~ N(0, sigma^2 1_n), any real n > 0:
    = mu E_{J~Poi(mu)} 1/(n/2+J) = mu int_0^1 t^{n/2-1} e^{-mu(1-t)} dt = (mu/a) 1F1(1; a+1; -mu),  a = n/2."""
    a = n / 2
    mu = np.atleast_1d(mu).astype(float)
    return np.array([float(m / a * mp.hyp1f1(1, a + 1, -m)) if m > 0 else 0.0 for m in mu])

for nn, kk, sig in ((3, 0.7, 0.5), (2, 0.3, 0.4)):          # n = 1: MC has infinite variance (1/|K| tail)
    g = rng.normal(scale=sig, size=(2_000_000, nn)); k = np.zeros(nn); k[0] = kk
    v = ((k + g) @ k) / np.einsum('ij,ij->i', k + g, k + g)
    mc = v.mean() if nn > 1 else np.mean(v)
    th = f_mu(kk**2 / (2 * sig**2), nn)[0]
    print(f'   f check n={nn}: MC {mc:.4f} +- {v.std() / np.sqrt(v.size):.4f}, closed {th:.4f}')
    if nn > 1:
        check(f'(b) closed form f(mu) vs MC, n={nn}', abs(mc - th) < 5 * v.std() / np.sqrt(v.size) + 1e-3)

def Ew_int(n, eps, M=1.0):
    """internal leg khat_int with density ~ exp(-khat^2/M^2) in n dims; two external legs N(0, eps^2 1_n) each.
    E[w_int] = E_Y[f(c Y)], Y ~ chi^2_n, c = M^2/(8 eps^2); with f(mu) = mu int_0^1 t^{a-1} e^{-mu(1-t)} dt and
    E[Y e^{-bY}] = 2a (1+2b)^{-a-1}:  E[w_int] = 2c int_0^1 (1 + 2c(1 - u^{1/a}))^{-a-1} du  (t = u^{1/a}), a = n/2."""
    a = mp.mpf(n) / 2; c = mp.mpf(M)**2 / (8 * mp.mpf(eps)**2)
    return float(2 * c * mp.quad(lambda u: (1 + 2 * c * (1 - u**(1 / a)))**(-a - 1), [0, 1 - 1 / (1 + c), 1]))

def Ew_int_strat(n, eps, M=1.0, NY=4000):
    from scipy.stats import gamma as gd
    Y = gd.ppf((np.arange(NY) + 0.5) / NY, n / 2, scale=2.0)
    return np.mean(f_mu((M**2 / 8) * Y / eps**2, n))

for nn, e in ((2.0, 0.1), (1.0, 0.03), (0.5, 0.1), (3.0, 0.05)):
    a1, a2 = Ew_int(nn, e), Ew_int_strat(nn, e)
    check(f'(b) E[w_int] closed 1D integral = stratified average of f (n={nn}, eps={e})', abs(a1 - a2) < 2e-3, f'{a1:.5f} vs {a2:.5f}')
# direct MC of the full configuration at n = 3
nn, e = 3, 0.2
kin = rng.normal(scale=np.sqrt(0.5), size=(2_000_000, nn)); g = rng.normal(scale=e, size=(2_000_000, nn)) + rng.normal(scale=e, size=(2_000_000, nn))
K = kin + g; v = np.einsum('ij,ij->i', kin, K) / np.einsum('ij,ij->i', K, K)
check('(b) E[w_int] closed form vs direct MC (n=3, eps=0.2)', abs(v.mean() - Ew_int(3, e)) < 5 * v.std() / np.sqrt(v.size), f'MC {v.mean():.4f} +- {v.std()/np.sqrt(v.size):.4f}, closed {Ew_int(3, e):.4f}')

print('\n(b) E[w_int] for a triangle subgraph with one internal bulk leg and two delocalized external legs')
print('      eps/M:      1        1e-1      1e-2      1e-3      1e-6')
tab = {}
for nn in (2.0, 1.0, 0.5, 0.1, 0.01):
    row = [Ew_int(nn, e) for e in (1.0, 1e-1, 1e-2, 1e-3, 1e-6)]
    tab[nn] = row
    print(f'   n = {nn:5.2f}: ' + '  '.join(f'{x:8.5f}' for x in row))
check('(b) eps -> 0 at fixed n: E[w_int] -> 1 (internal leg carries the anomaly)', all(tab[nn][-1] > 1 - 1e-3 for nn in tab))
print('   note: E[w_int] = M^2/(M^2+4 eps^2) for every n (Gaussian regression), so in this model the limits commute trivially')
lim0 = [Ew_int(1e-6, e) for e in (1.0, 1e-1, 1e-2, 1e-3)]
pred0 = [1 / (1 + 4 * e**2) for e in (1.0, 1e-1, 1e-2, 1e-3)]
print('   n -> 0 (n = 1e-6):', np.round(lim0, 6), ' vs M^2/(M^2+4eps^2):', np.round(pred0, 6))
check('(b) n -> 0 at fixed eps: E[w_int] = M^2/(M^2+4eps^2) -> 1 as eps -> 0: the two orders AGREE (no non-commutativity)',
      np.allclose(lim0, pred0, atol=1e-4))

# ---------------------------------------------------------------- (c) Bardeen bookkeeping
spec = np.array([[1.0, 1.0], [-1.0, 1.0]])          # Dirac fermion = two RH species, charges (V, A)
d = lambda i, j, k: np.sum(spec[:, i] * spec[:, j] * spec[:, k])
V_, A_ = 0, 1
s = 1e-3
G3, _, _ = tri.full(k1, k2, k3, np.array([[0.0], [0.0], [s]]), 1.0)
cV = legdiv(d(V_, V_, A_) * G3, k1, k2, k3)[0] / C
check('(c) VVA, V legs at khat = 0 exactly, A leg khat = s: V legs exactly conserved, A leg 6C', np.abs(cV[:2]).max() < 1e-7
      and abs(cV[2] - 6) < 1e-3, f'{np.round(cV.real, 6)}')
check('(c) 6C = i/2pi^2 (ABJ AVV)', abs(6 * C / (1j / (2 * np.pi**2)) - 1) < 1e-7)
for sv in (0.3, 1.0):
    G3, _, _ = tri.full(k1, k2, k3, np.array([[0.0], [0.0], [sv]]), 1.0)
    cV = legdiv(G3, k1, k2, k3)[0] / C
    print(f'   finite khat_A = {sv}: V-leg divergences / C = {np.abs(cV[:2]).max():.1e} (exact 4D WI on khat = 0 legs at finite khat), A leg {cV[2].real:.5f}')
check('(c) exact 4D WI on legs with khat = 0 holds at finite khat of the other leg (bulk WI; quadrature level)', np.abs(cV[:2]).max() < 1e-7)
cVV = 0.5 * 6; cAA = (1 / 6) * 3 * 2
check('(c) Bardeen ratio from d_VVA = d_AAA = 2: cVV:cAA = 3:1', abs(cVV / cAA - 3) < 1e-12)
# reachable counterterms with two U(1)'s: VVA weights (rho, rho, 1-2rho), VAA weights (sigma, (1-sigma)/2, (1-sigma)/2)
r = np.logspace(-3, 3, 13)
rho = r**2 / (2 * r**2 + 1); sig = r**2 / (r**2 + 2)
print('   width ratio r = eps_V/eps_A -> (w_V in VVA, w_V in VAA):', ' '.join(f'({a:.3f},{b:.3f})' for a, b in zip(rho[::3], sig[::3])))
print('   the image is the curve sigma = 2 rho/(1+... ) [one parameter]; e.g. (rho, sigma) = (0, 1) is not reachable')

# ---------------------------------------------------------------- (d) non-abelian algebra
lam = np.zeros((8, 3, 3), complex)
lam[0][0, 1] = lam[0][1, 0] = 1; lam[1][0, 1] = -1j; lam[1][1, 0] = 1j; lam[2][0, 0] = 1; lam[2][1, 1] = -1
lam[3][0, 2] = lam[3][2, 0] = 1; lam[4][0, 2] = -1j; lam[4][2, 0] = 1j; lam[5][1, 2] = lam[5][2, 1] = 1
lam[6][1, 2] = -1j; lam[6][2, 1] = 1j; lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
T = lam / 2
def sgn(p):
    return np.linalg.det(np.eye(len(p))[list(p)])
mx4 = 0; mx3 = 0
for idx in itertools.combinations(range(8), 4):
    tot = sum(sgn(p) * np.trace(T[idx[p[0]]] @ T[idx[p[1]]] @ T[idx[p[2]]] @ T[idx[p[3]]]) for p in itertools.permutations(range(4)))
    mx4 = max(mx4, abs(tot))
for idx in itertools.combinations(range(8), 3):
    tot = sum(sgn(p) * np.trace(T[idx[p[0]]] @ T[idx[p[1]]] @ T[idx[p[2]]]) for p in itertools.permutations(range(3)))
    mx3 = max(mx3, abs(tot))
check('(d) tr(T^[a T^b T^c T^d]) = 0 for SU(3) (simple-G box argument)', mx4 < 1e-12, f'{mx4:.1e}')
check('(d) tr(T^[a T^b T^c]) != 0 (= i f^abc/2 x 3!/...): eps f^abc A A A B is Bose-allowed in G x U(1)', mx3 > 0.1, f'max {mx3:.3f}')
# 4D log-divergent coefficient of the odd box, one colour ordering: tr[g5 g^m l g^n l g^r l g^s l] angular average
gl = np.eye(4)
acc = np.zeros((4, 4, 4, 4), complex)
for m_, n_, r_, s_ in itertools.product(range(4), repeat=4):
    if len({m_, n_, r_, s_}) < 4:
        continue
    tot = 0
    for (al, be, ga, de) in itertools.product(range(4), repeat=4):
        wgt = gl[al, be] * gl[ga, de] + gl[al, ga] * gl[be, de] + gl[al, de] * gl[be, ga]
        if wgt:
            tot += wgt * np.trace(g5 @ gam[m_] @ gam[al] @ gam[n_] @ gam[be] @ gam[r_] @ gam[ga] @ gam[s_] @ gam[de])
    acc[m_, n_, r_, s_] = tot
check('(d) odd box: 4D log-divergent coefficient vanishes per colour ordering (symmetric integration)', np.abs(acc).max() < 1e-10,
      f'max {np.abs(acc).max():.1e}')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
