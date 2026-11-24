"""refF6 / r3: (i) K = 0 two-insertion transverse factors with DD / c insertions at small T: omega dependence at fixed
khat, t_i (test of the 'T -> 0 boundary term is omega independent' step);  (ii) species sum and fold (claim 4 numbers).
Referee code, n = 1 explicit matrices (Lemma 1 makes n = 1 sufficient for one transverse vector)."""
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad

import scipy.sparse as sp

def build(Nb, w):
    a = sp.diags(np.sqrt(np.arange(1, Nb)), 1)
    x = ((a + a.T) / np.sqrt(2 * w)).toarray()
    ev, V = np.linalg.eigh(x)
    f = sp.csr_matrix(np.array([[0., 1.], [0., 0.]]))
    A = sp.kron(a, sp.eye(2)).tocsr(); Psi = sp.kron(sp.eye(Nb), f).tocsr()
    DD = (np.sqrt(2 * w) * (Psi.T @ A + Psi @ A.T)).tocsr()
    c = (Psi.T - Psi).tocsr()
    par = np.tile([1., -1.], Nb)
    nb = np.repeat(np.arange(Nb), 2); nf = np.tile([0, 1], Nb)
    h = 2 * w * (nb + nf)
    mask = (nb <= 0.6 * Nb).astype(float)
    def E(k):
        Vk = V * np.exp(1j * k * ev)[None, :]
        Eb = Vk @ V.T
        out = np.zeros((2 * Nb, 2 * Nb), complex)
        out[0::2, 0::2] = Eb; out[1::2, 1::2] = Eb
        return out
    return dict(DD=DD, c=c, par=par, h=h, mask=mask, E=E)

print('(i) K=0 factors, khat = 1.0, t1 = 0.4 T, t2 = 0.6 T  [flat prediction for f00: exp(-khat^2 t1 t2 / T)]')
k = 1.0
rows = {}
WS = (0.15, 0.3, 0.6); TS = (0.4, 0.2, 0.1)
for w in WS:
    Nb = 1100
    B = build(Nb, w)
    Ep, Em = B['E'](k), B['E'](-k)
    DD, c = B['DD'], B['c']
    EpD = (DD.T @ Ep.T).T            # Ep @ DD
    EmD = (DD.T @ Em.T).T            # Em @ DD
    EpD2 = (DD.T @ EpD.T).T          # Ep @ DD @ DD
    cEpD = c @ EpD
    for T in TS:
        t1, t2 = 0.4 * T, 0.6 * T
        d1 = np.exp(-t1 * B['h']) * B['mask']; d2 = np.exp(-t2 * B['h']) * B['mask']
        def St(L, R):   # Str[L h1 R h2] = sum_ij par_i L_ij d1_j R_ji d2_i
            return np.sum((B['par'] * d2)[:, None] * L * d1[None, :] * R.T)
        f00 = St(Ep, Em); fDD = St(EpD, EmD); fD2 = St(EpD2, Em); fcD = St(cEpD, Em)
        rows[(w, T)] = (f00, fDD, fD2, fcD)
        print(f'  w={w:4.2f} T={T:5.3f}: f00={f00.real:.8f} (flat {np.exp(-k*k*t1*t2/T):.8f})  fDD={fDD.real:+.6f}{fDD.imag:+.1e}i'
              f'  fD2={fD2.real:+.6f}{fD2.imag:+.1e}i  fcD={fcD.real:+.6f}{fcD.imag:+.6f}i', flush=True)
print('  omega-spread over w at each T:')
for T in TS:
    for j, name in enumerate(('f00', 'fDD', 'fD2', 'fcD')):
        vals = np.array([rows[(w, T)][j] for w in WS])
        print(f'    T={T}: {name}: {np.round(vals, 6)}  spread = {np.ptp(vals.real) + np.ptp(vals.imag):.3e}')

# ---------------------------------------------------------------- (ii) species, closed form F = 2 int Delta I0
print('\n(ii) species sum (closed form F, own simplex rule and quad)')
g, wg = roots_legendre(40); g = 0.5 * (g + 1); wg = 0.5 * wg
X, W = [], []
for u, wu in zip(g, wg):           # Duffy from vertex x3 = 1 plus symmetric clustering
    for v, wv in zip(g, wg):
        uu = u * u
        X.append([uu * v, uu * (1 - v), 1 - uu]); W.append(wu * wv * uu * 2 * u)
X, W = np.array(X), np.array(W)
k2 = 0.3 * np.array([0.3, -0.5, 0.2, 0.7]); k3 = 0.3 * np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
p = np.array([-k1, k3, np.zeros(4)])
Pm = X @ p
Delta = X @ np.einsum('ia,ia->i', p, p) - np.einsum('na,na->n', Pm, Pm)
def F(kh, w):
    lam = kh**2 / (2 * w)
    I0 = np.array([quad(lambda T: np.exp(-0.5 * lam / np.tanh(w * T) - T * D), 0, np.inf, limit=300)[0] for D in Delta])
    return 2 * np.sum(W * Delta * I0)
print(f'  sum w = {W.sum():.12f};  F(1e-6, 1) = {F(1e-6, 1.0):.9f}')
species = [(6, -1 / 6, 0.7), (3, 2 / 3, 1.3), (3, -1 / 3, 0.9), (2, 1 / 2, 1.6), (1, -1.0, 0.5)]
for kh in (0.3, 0.7):
    tot = sum(m * Y**3 * F(kh, w) for m, Y, w in species)
    low = sum(m * Y**3 * np.exp(-kh**2 / (4 * w)) for m, Y, w in species)
    print(f'  khat={kh}: sum Y^3 F_i = {tot:+.6f} C_cov   (low-momentum {low:+.6f})')
