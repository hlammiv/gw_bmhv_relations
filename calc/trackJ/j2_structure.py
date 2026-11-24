"""Tensor structure of the kernels (R-only model): fits to delta/epsilon structures with exact residual check."""
import numpy as np, itertools
from jlib import *
rng = np.random.default_rng(7)
def eps4():
    e = np.zeros((4,)*4)
    for p in itertools.permutations(range(4)):
        e[p] = np.linalg.det(np.eye(4)[list(p)])
    return e
E4 = eps4(); d4 = np.eye(4)
for dim in (2, 4):
    ker = load_kernels(dim)
    print(f"===== d={dim}: number of nonzero kernel components by (n,chi):")
    cnt = {}
    for (n, chi, mus) in ker: cnt[(n, chi)] = cnt.get((n, chi), 0)+1
    print(cnt)
ker = load_kernels(4)
def fit(n, chi, basis, names, ntest=6):
    """least squares fit K = sum c_i basis_i(p) on random momenta; returns coefficients and residual"""
    rows, rhs = [], []
    for _ in range(ntest):
        ps = rng.normal(size=(n, 4))
        for mus in itertools.product(range(4), repeat=n):
            rows.append([b(mus, ps) for b in basis]); rhs.append(keval(ker, n, chi, mus, ps))
    A = np.array(rows, dtype=complex); b = np.array(rhs, dtype=complex)
    c, *_ = np.linalg.lstsq(A, b, rcond=None)
    res = np.abs(A@c-b).max()
    print(f"n={n} chi={chi}: max residual {res:.2e}  (|K|max {np.abs(b).max():.3f})")
    for nm, x in zip(names, c):
        if abs(x) > 1e-10: print(f"    {nm:28s} {x.real:+.6f} {x.imag:+.6f}i")
    return c, res
# n=1
fit(1, 'R', [lambda mu, p: p[0]@p[0]*p[0][mu[0]]], ['p^2 p_mu'])
fit(1, 'L', [lambda mu, p: p[0]@p[0]*p[0][mu[0]]], ['p^2 p_mu'])
# n=2
b2 = [lambda mu, p: d4[mu]*(p[0]@p[0]), lambda mu, p: d4[mu]*(p[0]@p[1]), lambda mu, p: d4[mu]*(p[1]@p[1]),
      lambda mu, p: p[0][mu[0]]*p[0][mu[1]], lambda mu, p: p[0][mu[0]]*p[1][mu[1]],
      lambda mu, p: p[1][mu[0]]*p[0][mu[1]], lambda mu, p: p[1][mu[0]]*p[1][mu[1]],
      lambda mu, p: np.einsum('rs,r,s', E4[mu[0], mu[1]], p[0], p[1])]
n2 = ['d p1^2', 'd p1.p2', 'd p2^2', 'p1m p1n', 'p1m p2n', 'p2m p1n', 'p2m p2n', 'eps(m,n,p1,p2)']
for chi in ('RR', 'RL', 'LR', 'LL'): fit(2, chi, b2, n2)
# n=3
b3, n3 = [], []
for j in range(3):
    b3 += [lambda mu, p, j=j: d4[mu[0], mu[1]]*p[j][mu[2]], lambda mu, p, j=j: d4[mu[0], mu[2]]*p[j][mu[1]],
           lambda mu, p, j=j: d4[mu[1], mu[2]]*p[j][mu[0]], lambda mu, p, j=j: E4[mu[0], mu[1], mu[2]]@p[j]]
    n3 += [f'd_mn p{j+1}_r', f'd_mr p{j+1}_n', f'd_nr p{j+1}_m', f'eps(m,n,r,p{j+1})']
for chi in ('RRR',): fit(3, chi, b3, n3)
# n=4
b4 = [lambda mu, p: d4[mu[0], mu[1]]*d4[mu[2], mu[3]], lambda mu, p: d4[mu[0], mu[2]]*d4[mu[1], mu[3]],
      lambda mu, p: d4[mu[0], mu[3]]*d4[mu[1], mu[2]], lambda mu, p: E4[mu]]
n4 = ['d_mn d_rs', 'd_mr d_ns', 'd_ms d_nr', 'eps']
for chi in ('RRRR', 'RRRL', 'RLRL', 'RRLL', 'LLLL'):
    if any(k[0] == 4 and k[1] == chi for k in ker): fit(4, chi, b4, n4)
    else: print('n=4', chi, ': identically zero')
