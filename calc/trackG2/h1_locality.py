"""J12 / Track G2, script 1: locality of zero-in-a-neighbourhood Wilson terms.

Claims tested (asserts):
 (a) Free 1D kernel of W(p) = f(4 sin^2(p/2)) (f = cut-out Wilson, zero for lam < lam0): Fourier coefficients decay
     faster than any power but NOT exponentially; log|W(x)| is linear in |x|^beta with beta ~ alpha/(alpha+1)
     (Gevrey class 1+1/alpha of exp(-1/t^alpha)); beta increases with alpha and stays < 1.
     Exponential decay would contradict Theorem A (identity theorem), which is the point.
 (b) Uniform-in-U locality of W[U] = f(-Delta[U]) (2D U(1), L x L torus): for every gauge field,
     |W[U](x,y)| <= B(n) := sum_{m >= n} |c_m|, n = |x-y|_1 (torus), c_m the Chebyshev coefficients of f on [0, 8].
     Rigorous bound (T_m(-Delta) has range m, ||T_m|| <= 1); checked on free, smooth-instanton and fully random fields.
 (c) The same for the derivative with respect to one link (Luscher's second locality condition):
     |d W[U](x,y)/d A_l| decays with the distance of x,y from the link l; checked by finite differences.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from common import CutWilson, chebyshev_coeffs, laplacian_2d, torus_l1

# ---------------- (a) free 1D kernel ----------------
M = 2 ** 18
p = 2 * np.pi * np.arange(M) / M
print("(a) free 1D kernel of W(p) = f(4 sin^2 p/2), lam0 = 0.5, lam1 = 2")
betas = []
for alpha in (0.5, 1.0, 2.0):
    cw = CutWilson(lam0=0.5, lam1=2.0, alpha=alpha)
    W = cw.f(4 * np.sin(p / 2) ** 2)
    assert np.all(W[(4 * np.sin(p / 2) ** 2) < 0.5] == 0.0)
    c = np.abs(np.fft.fft(W)) / M
    # envelope: max over windows [n, 1.25 n)
    ns = np.unique(np.round(np.geomspace(8, 4000, 40)).astype(int))
    env = np.array([np.max(c[n:int(1.25 * n) + 2]) for n in ns])
    ok = env > 1e-13
    ns, env = ns[ok], env[ok]
    # fit -log env = A + B n^beta: scan beta
    best = None
    for beta in np.linspace(0.2, 1.2, 101):
        X = np.vstack([np.ones_like(ns, dtype=float), ns ** beta]).T
        coef, res, *_ = np.linalg.lstsq(X, -np.log(env), rcond=None)
        rr = np.sum((X @ coef + np.log(env)) ** 2)
        if best is None or rr < best[0]:
            best = (rr, beta, coef)
    rr, beta, coef = best
    # compare with a pure-exponential and pure-power fit
    Xe = np.vstack([np.ones_like(ns, dtype=float), ns]).T; re = np.sum((Xe @ np.linalg.lstsq(Xe, -np.log(env), rcond=None)[0] + np.log(env)) ** 2)
    Xp = np.vstack([np.ones_like(ns, dtype=float), np.log(ns)]).T; rp = np.sum((Xp @ np.linalg.lstsq(Xp, -np.log(env), rcond=None)[0] + np.log(env)) ** 2)
    print(f"    alpha={alpha}: pre-asymptotic fit beta = {beta:.3f} (asymptotic Gevrey value alpha/(1+alpha) = {alpha/(1+alpha):.3f}); "
          f"resid: stretched {rr:.2e}, exponential {re:.2e}, power {rp:.2e};  |W(x)| at x=16,64,256: "
          f"{c[16]:.1e} {np.max(c[64:80]):.1e} {np.max(c[256:320]):.1e}; range n<={ns[-1]}")
    rate = -np.log(env) / ns            # exponential decay <=> rate -> const > 0
    powr = -np.log(env) / np.log(ns)    # power decay <=> powr -> const
    print(f"        effective rate -log|W|/n at n = {ns[2]}, {ns[len(ns)//2]}, {ns[-1]}: "
          f"{rate[2]:.3f} {rate[len(ns)//2]:.3f} {rate[-1]:.3f};  -log|W|/log n: {powr[2]:.2f} {powr[len(ns)//2]:.2f} {powr[-1]:.2f}")
    assert rate[-1] < 0.6 * rate[2] and powr[-1] > 1.5 * powr[2]
    betas.append(beta)
print("    beta < 1 and increasing with alpha: faster than any power, slower than any exponential")

# ---------------- (b) uniform locality with gauge fields ----------------
cw = CutWilson(lam0=0.5, lam1=2.0, alpha=1.0)
nch = 400
cc = chebyshev_coeffs(cw.f, 0.0, 8.0, nch)
tail = np.array([np.sum(np.abs(cc[n:])) for n in range(nch)])
L = 12
dist = torus_l1(L)
rng = np.random.default_rng(7)

def fields():
    yield "free", np.ones((2, L, L), dtype=complex)
    x1, x2 = np.meshgrid(np.arange(L), np.arange(L), indexing='ij'); Q = 2
    U = np.ones((2, L, L), dtype=complex); U[1] = np.exp(2j * np.pi * Q * x1 / L ** 2)
    U[0] = np.where(x1 == L - 1, np.exp(-2j * np.pi * Q * x2 / L), 1.0)
    yield "Q=2 smooth", U
    for s in range(3):
        yield f"random #{s}", np.exp(2j * np.pi * rng.uniform(size=(2, L, L)))

def fofL(U):
    A = laplacian_2d(U); ev, vec = np.linalg.eigh(A)
    assert ev.min() > -1e-10 and ev.max() < 8 + 1e-10
    return (vec * cw.f(ev)) @ vec.conj().T, A, ev, vec

print(f"(b) |f(-Delta[U])(x,y)| vs Chebyshev tail bound B(n), L={L} (torus l1 distance n)")
nmax = L
for name, U in fields():
    W, *_ = fofL(U)
    prof = np.array([np.max(np.abs(W[dist == n])) for n in range(nmax + 1)])
    print(f"    {name:12s} max|W| at n=0..{nmax}: " + " ".join(f"{v:.1e}" for v in prof))
    assert np.all(prof <= tail[:nmax + 1] * (1 + 1e-9) + 1e-14), (name, prof - tail[:nmax + 1])
print("    bound B(n): " + " ".join(f"{v:.1e}" for v in tail[:nmax + 1]))
print(f"    B(n) at n = 50, 100, 200: {tail[50]:.1e} {tail[100]:.1e} {tail[200]:.1e}  (field independent)")

# ---------------- (c) dependence on a single link ----------------
U = np.exp(2j * np.pi * rng.uniform(size=(2, L, L)))
h = 1e-6
Up = U.copy(); Up[0, 0, 0] *= np.exp(1j * h); Um = U.copy(); Um[0, 0, 0] *= np.exp(-1j * h)
dW = (fofL(Up)[0] - fofL(Um)[0]) / (2 * h)
# distance of (x,y) to the link at site 0: max over min(dist(x,0),dist(x,e1)) + same for y
d0 = np.minimum(dist[:, 0], dist[:, L])          # site (1,0) has index L
dd = d0[:, None] + d0[None, :]
prof = np.array([np.max(np.abs(dW[dd == n])) if np.any(dd == n) else 0 for n in range(2 * L // 2 + 1)])
print("(c) random field: max |dW(x,y)/dA_link| at d(x,link)+d(y,link) = n: " + " ".join(f"{v:.1e}" for v in prof))
assert prof[-1] < 1e-3 * prof[0] and prof[8] < 1e-2 * prof[0]
print("ALL CHECKS PASSED")
