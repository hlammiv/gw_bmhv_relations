"""v3: Reisz power-counting hypotheses for the D8 cut-out Wilson operator D_naive[U] + f(-Delta[U]) (J12 remainder).

The hypotheses are taken in the form of Capitani, hep-lat/0211036, Sec. 'The power counting theorem of Reisz' (who
follows Luscher's Les Houches 1988 presentation): (V1) V = a^-w F(ak, aq; am), F smooth and periodic; (V2) continuum
limit of V exists; (C1) C_i = a^-2 G_i(a l; am), G_i smooth periodic; (C2) lim C_i = l^2 + m^2; (C3) |C_i| >= A (lhat^2 + m^2)
for all l in the BZ and a <= a0; (L1, L2) integer momentum routing.  Reisz's papers themselves are not in papers/.

Computed here (the only hypothesis that is a quantitative inequality, C3):
 (a) A(f) = min over the 4D Brillouin zone of G0(x)/xhat^2,  G0 = sum_mu sin^2 x_mu + f(xhat^2)^2,  xhat^2 = sum 4 sin^2(x_mu/2),
     for the four D8 cut-outs, Wilson (r = 1) and naive fermions (f = 0, A = 0: doublers).  With a bare mass m >= 0 and
     f >= 0, (f + am)^2 >= f^2 + (am)^2, so the same A works for C3 with mass.
 (b) 2D illustration of what C3 buys: J(am) = (am)^2 int_BZ d^2x/(2pi)^2 G(x; am)^-2, G = sum sin^2 + (f + am)^2, has
     negative degree (2 - 4 = -2); Reisz: lim_{a->0} J = continuum value m^2 int d^2k/(2pi)^2 (k^2+m^2)^-2 = 1/(4 pi).
     Naive fermions violate C3 and give 4/(4 pi) (doublers).  Cut-outs (in 2D the doublers have xhat^2 = 4, 8 > lam1).
"""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, '..', 'trackG2'))
import numpy as np
from common import CutWilson            # calc/trackG2/common.py (the D8 cut-out function)
from tf11_common import check, finish

cuts = [(0.5, 2.0), (1.0, 3.0), (0.1, 1.0), (0.02, 0.2)]
ops = [('naive', lambda l: 0.0 * l), ('Wilson r=1', lambda l: 0.5 * l)] + \
      [(f'cut-out {c}', CutWilson(lam0=c[0], lam1=c[1], alpha=1.0).f) for c in cuts]

# ------------------------------------------------------------------ (a) C3 constant in 4D
print('(a) C3 constant A = min_BZ [sum sin^2 x + f(xhat^2)^2] / xhat^2  (4D; grid on [0,pi]^4 ordered x1>=x2>=x3>=x4, then local refinement)')
n = 49
g = np.linspace(0.0, np.pi, n)
X = np.array(np.meshgrid(g, g, g, g, indexing='ij')).reshape(4, -1)
X = X[:, (X[0] >= X[1]) & (X[1] >= X[2]) & (X[2] >= X[3]) & (X.sum(0) > 0)]


def ratio(f, X):
    s2 = (np.sin(X)**2).sum(0); lh = (4 * np.sin(X / 2)**2).sum(0)
    return (s2 + f(lh)**2) / lh


Avals = {}
for name, f in ops:
    rr = ratio(f, X)
    i = np.argmin(rr); x0 = X[:, i]
    # local refinement around the grid minimum
    best, xb = rr[i], x0.copy()
    h = np.pi / (n - 1)
    for _ in range(4):
        loc = np.array(np.meshgrid(*[np.clip(xb[m] + np.linspace(-h, h, 9), 0, np.pi) for m in range(4)], indexing='ij')).reshape(4, -1)
        loc = loc[:, loc.sum(0) > 0]
        rl = ratio(f, loc); j = np.argmin(rl)
        if rl[j] < best:
            best, xb = rl[j], loc[:, j]
        h /= 4
    Avals[name] = best
    lh = (4 * np.sin(xb / 2)**2).sum()
    print(f'   {name:24s}: A = {best:.6f} at x = {np.round(xb, 4).tolist()} (xhat^2 = {lh:.4f})', flush=True)
check('(a) naive fermions violate C3 (A = 0 at the doubler corners)', Avals['naive'] < 1e-12)
check('(a) Wilson and all four D8 cut-outs satisfy C3 (A > 0)', all(Avals[nm] > 0.05 for nm, _ in ops[1:]),
      ', '.join(f'{nm}: {Avals[nm]:.4f}' for nm, _ in ops[1:]))
# inside the cut-out region N (xhat^2 < lam0) the propagator is the naive one; there sum sin^2 >= (1 - lam0/4) xhat^2
for c in cuts:
    print(f'   bound inside N for {c}: 1 - lam0/4 = {1 - c[0]/4:.3f}')

# ------------------------------------------------------------------ (b) 2D convergence illustration
print('\n(b) 2D: J(am) = (am)^2 int_BZ d^2x/(2pi)^2 [sum sin^2 x + (f + am)^2]^-2;  continuum (Reisz) value 1/(4 pi) = '
      f'{1/(4*np.pi):.6f}')


def nodes_1d(am):
    """composite Gauss-Legendre on [0, pi], graded towards 0 and towards pi (doubler of naive fermions)."""
    br = [0.0] + list(am * 2.0**np.arange(-3, 12)); br = [b for b in br if b < 0.4] + list(np.arange(0.4, np.pi - 0.4, 0.05))
    tail = [np.pi - b for b in reversed([b for b in br if 0 < b < 0.4])]
    br = sorted(set(br + tail + [np.pi]))
    xg, wg = np.polynomial.legendre.leggauss(10)
    xs, ws = [], []
    for a_, b_ in zip(br[:-1], br[1:]):
        xs.append(0.5 * (b_ - a_) * xg + 0.5 * (a_ + b_)); ws.append(0.5 * (b_ - a_) * wg)
    return np.concatenate(xs), np.concatenate(ws)


res = {}
ams = [0.2, 0.1, 0.05, 0.025, 0.0125]
for name, f in ops:
    vals = []
    for am in ams:
        x, wx = nodes_1d(am)
        X1, X2 = np.meshgrid(x, x, indexing='ij'); W = np.outer(wx, wx)
        s2 = np.sin(X1)**2 + np.sin(X2)**2; lh = 4 * np.sin(X1 / 2)**2 + 4 * np.sin(X2 / 2)**2
        G = s2 + (f(lh) + am)**2
        vals.append(am**2 * 4 * (W / G**2).sum() / (2 * np.pi)**2)
    res[name] = vals
    print(f'   {name:24s}: ' + ', '.join(f'am={am}: {v * 4 * np.pi:.5f}' for am, v in zip(ams, vals)) + '   (units of 1/(4 pi))', flush=True)
check('(b) naive fermions: limit 4 x continuum (doublers; C3 fails)', abs(res['naive'][-1] * 4 * np.pi - 4) < 0.02)
check('(b) Wilson and cut-outs: limit = continuum value (C3 holds)',
      all(abs(res[nm][-1] * 4 * np.pi - 1) < 0.02 for nm, _ in ops[1:]),
      ', '.join(f'{nm}: {res[nm][-1] * 4 * np.pi:.4f}' for nm, _ in ops[1:]))
finish()
