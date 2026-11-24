"""r4: Reisz (C3) constant A = min_BZ [sum sin^2 x + f(xhat^2)^2]/xhat^2 for the D8 cut-out Wilson term, own code:
S_a(t) = e^{-1/t^a}/(e^{-1/t^a} + e^{-1/(1-t)^a}), f(l) = (r/2) l S_a((l - l0)/(l1 - l0)), r = 1, a = 1 (G2 Prop. B).
Global search: random multistart + Nelder-Mead on the 4D BZ (no symmetry reduction), and a 1D scan along the axis,
the (1,1,0,0) and (1,1,1,1) diagonals."""
import numpy as np
from scipy.optimize import minimize


def S(t, a=1.0):
    t = np.clip(t, 0, 1)
    with np.errstate(divide='ignore', over='ignore', invalid='ignore'):
        e0 = np.where(t > 0, np.exp(-1 / np.where(t > 0, t, 1)**a), 0.0)
        e1 = np.where(t < 1, np.exp(-1 / np.where(t < 1, 1 - t, 1)**a), 0.0)
        return np.where(t <= 0, 0.0, np.where(t >= 1, 1.0, e0 / (e0 + e1)))


def make_f(l0, l1):
    return lambda l: 0.5 * l * S((l - l0) / (l1 - l0))


def ratio(x, f):
    x = np.atleast_2d(x)
    s2 = (np.sin(x)**2).sum(1); lh = (4 * np.sin(x / 2)**2).sum(1)
    return (s2 + f(lh)**2) / np.maximum(lh, 1e-300)


rng = np.random.default_rng(7)
for (l0, l1) in [(0.5, 2.0), (1.0, 3.0), (0.1, 1.0), (0.02, 0.2)]:
    f = make_f(l0, l1)
    best = (9, None)
    starts = rng.uniform(-np.pi, np.pi, size=(400, 4))
    vals = ratio(starts, f)
    for x0 in starts[np.argsort(vals)[:60]]:
        r = minimize(lambda x: ratio(x, f)[0], x0, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-13, maxiter=20000))
        if r.fun < best[0]:
            best = (r.fun, r.x)
    lines = {}
    for name, dvec in [('axis', [1, 0, 0, 0]), ('diag2', [1, 1, 0, 0]), ('diag4', [1, 1, 1, 1])]:
        t = np.linspace(1e-4, np.pi, 200001)
        X = t[:, None] * np.array(dvec)[None, :]
        rr = ratio(X, f); i = np.argmin(rr); lines[name] = (rr[i], t[i])
    xb = best[1]; lh = (4 * np.sin(xb / 2)**2).sum()
    print(f'cut-out ({l0}, {l1}): global min A = {best[0]:.6f} at |x| comps {np.round(np.sort(np.abs((xb + np.pi) % (2*np.pi) - np.pi))[::-1], 4)}, xhat^2 = {lh:.4f};  '
          + ', '.join(f'{k}: {v[0]:.6f} (t = {v[1]:.4f})' for k, v in lines.items()))
fw = lambda l: 0.5 * l
print('Wilson r = 1: axis min', ratio(np.linspace(1e-4, np.pi, 10001)[:, None] * np.array([1, 0, 0, 0]), fw).min())
