"""Referee (independent) one-loop additive mass for D = D_naive[U] + f(-Delta[U]), 4D U(1), Feynman gauge, p = 0.
Own derivation (no worker / trackG imports). U = exp(igA), A_mu(x) at link midpoint.
  D_naive^(1)(p',p) = i gamma_mu cos(th),  L^(1)(p',p) = 2 sin(th),  th = (p+p')_mu/2
  tadpole (contracted A_mu(x)^2 -> Z0-type): D_naive^(2)(0,0) = 0,  L^(2)(p,p) = sum_mu cos p_mu * <A^2>
  f(L)^(2)(0,0) = f'(0) L^(2) + sum_q f[0,lam_q,0] L1(0,q) L1(q,0)
Scalar part (1/4 tr) of Sigma(0)/g^2 = int_k G(k) { d f'(0) + lam_k f[0,lam_k,0]
                     - sum_mu [2 a_mu c_mu s_mu + (a_mu^2 - c_mu^2) W] / (s^2 + W^2) },
  c = cos(k/2), s = sin k, a = f[lam_k,0] 2 sin(k/2), W = f(lam_k), G = 1/khat^2.
Quadrature: Gauss-Legendre on [0,pi]^4 (reflection symmetry), map k = pi u^3 (different from worker's map).
"""
import sys
import numpy as np

def step(t, al=1.0):
    t = np.atleast_1d(np.asarray(t, float)); out = (t >= 1).astype(float)
    m = (t > 0) & (t < 1); tm = t[m]
    A = np.exp(-1 / tm**al); B = np.exp(-1 / (1 - tm)**al); out[m] = A / (A + B); return out

def make_f(l0, l1, r=1.0):
    if l0 is None:
        return (lambda l: 0.5 * r * l), 0.5 * r
    return (lambda l: 0.5 * r * l * step((l - l0) / (l1 - l0))), 0.0

def sigma(f, fp0, N, d=4):
    u, w = np.polynomial.legendre.leggauss(N); u = 0.5 * (u + 1); w = 0.5 * w
    k1 = np.pi * u**3; j1 = w * 3 * np.pi * u**2
    tot = 0.0
    K = np.meshgrid(k1, k1, k1, indexing='ij'); J = j1[:, None, None] * j1[None, :, None] * j1[None, None, :]
    for i in range(N):
        k = [np.full_like(K[0], k1[i]), K[0], K[1], K[2]]
        kh2 = sum(4 * np.sin(x / 2)**2 for x in k); lam = kh2
        W = f(lam); s2 = sum(np.sin(x)**2 for x in k)
        fq = W / lam                       # f[lam,0]
        f2 = (fq - fp0) / lam              # f[0,lam,0]
        sun = 0.0
        for x in k:
            c = np.cos(x / 2); a = fq * 2 * np.sin(x / 2); s = np.sin(x)
            sun = sun + 2 * a * c * s + (a * a - c * c) * W
        integ = (d * fp0 + lam * f2 - sun / (s2 + W * W)) / kh2
        tot += j1[i] * np.sum(J * integ)
    return tot * 16 / (2 * np.pi)**4

def Z0(N):
    u, w = np.polynomial.legendre.leggauss(N); u = 0.5 * (u + 1); w = 0.5 * w
    k1 = np.pi * u**3; j1 = w * 3 * np.pi * u**2
    K = np.meshgrid(k1, k1, k1, indexing='ij'); J = j1[:, None, None] * j1[None, :, None] * j1[None, None, :]
    tot = 0.0
    for i in range(N):
        kh2 = 4 * np.sin(k1[i] / 2)**2 + sum(4 * np.sin(x / 2)**2 for x in K)
        tot += j1[i] * np.sum(J / kh2)
    return tot * 16 / (2 * np.pi)**4

if __name__ == "__main__":
    Ns = [int(a) for a in sys.argv[1:]] or [24, 32]
    cases = [("Wilson", None, None), ("cut(0.5,2)", 0.5, 2.0), ("cut(1,3)", 1.0, 3.0), ("cut(0.02,0.2)", 0.02, 0.2),
             ("cut(0.002,0.02)", 0.002, 0.02)]
    for N in Ns:
        z = Z0(N)
        print(f"N={N}: Z0 = {z:.6f}")
        for name, l0, l1 in cases:
            f, fp0 = make_f(l0, l1)
            print(f"   {name:16s} Sigma_scalar(0)/g^2 = {sigma(f, fp0, N):.6f}", flush=True)
