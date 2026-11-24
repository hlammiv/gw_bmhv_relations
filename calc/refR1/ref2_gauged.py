"""Referee R1, script 2 (independent; no imports from calc/trackR1).
 A. O(g) gauged Wilson R_1(p',p) = -2 [S(p') V_mu(p',p) S(p)]_even in 2D, U = exp(i g A), plane-wave A_mu.
    Vertex (derived here): V_mu = -(i/2)[(r - g_mu) e^{i p_mu} - (r + g_mu) e^{-i p'_mu}].  Test t |R_1(t e, p)| as t -> 0.
    Control: same with S replaced by the free overlap propagator and the overlap vertex by finite differences (R_A = 1 => R_1 = 0).
 B. Non-perturbative gauged Wilson R_A(x,0) = S + g5 S g5 in a smooth Q = 0 dipole of FIXED size near the source,
    L = 96, 192: is the tail ~ 1/|x| (C3(d-1), the O(g) power) or non-decaying?
 C. BMHV per-mode lattice R_A(khat) (2D lattice, 4x4 spin) in a Q = 1 bump: identity -2i mu gh (-Dbar^2+mu^2)^{-1}
    and decay rate vs Combes-Thomas bound ln(1+mu/4).
"""
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
I2 = np.eye(2)
g = [s1, s2]

def even(M, G5):
    return 0.5 * (M + G5 @ M @ G5)

print("A. O(g) Wilson R_1, 2D")
def Dw(pp, r=1.0):
    return sum(r * (1 - np.cos(pp[m])) * I2 + 1j * np.sin(pp[m]) * g[m] for m in range(2))
def Vw(pq, pp, m, r=1.0):
    return -0.5j * ((r * I2 - g[m]) * np.exp(1j * pp[m]) - (r * I2 + g[m]) * np.exp(-1j * pq[m]))
# check the vertex against a finite-difference derivative of a gauged D in a plane wave on a small lattice
Lc = 8; rng = np.random.default_rng(3)
def Dgauged(A, r=1.0):
    V = Lc * Lc; D = np.zeros((2 * V, 2 * V), complex)
    for x1 in range(Lc):
        for x2 in range(Lc):
            i = x1 * Lc + x2
            D[2*i:2*i+2, 2*i:2*i+2] += 2 * r * I2
            for m in range(2):
                y = [x1, x2]; y[m] = (y[m] + 1) % Lc; j = y[0] * Lc + y[1]
                U = np.exp(1j * A[m, x1, x2])
                D[2*i:2*i+2, 2*j:2*j+2] += -0.5 * (r * I2 - g[m]) * U
                D[2*j:2*j+2, 2*i:2*i+2] += -0.5 * (r * I2 + g[m]) * np.conj(U)
    return D
k = 2 * np.pi / Lc
pp = np.array([k * 1, k * 2]); pq = np.array([k * 3, k * 1]); q = pq - pp
x1, x2 = np.meshgrid(np.arange(Lc), np.arange(Lc), indexing="ij")
for m in range(2):
    eps = 1e-6
    A = np.zeros((2, Lc, Lc)); A[m] = eps * np.cos(q[0] * x1 + q[1] * x2)
    A2 = np.zeros((2, Lc, Lc)); A2[m] = eps * np.sin(q[0] * x1 + q[1] * x2)
    dD = (Dgauged(A) - Dgauged(-A)) / (2 * eps) + 1j * (Dgauged(A2) - Dgauged(-A2)) / (2 * eps)  # response to e^{iqx}
    psi = np.kron(np.exp(1j * (pp[0] * x1 + pp[1] * x2)).ravel()[:, None], np.eye(2))
    phib = np.kron(np.exp(1j * (pq[0] * x1 + pq[1] * x2)).ravel()[:, None], np.eye(2))
    Vnum = phib.conj().T @ dD @ psi / (Lc * Lc)
    print(f"   vertex check mu={m}: |V_num - V_formula| = {np.max(np.abs(Vnum - Vw(pq, pp, m))):.1e}")
G5 = s3
for p in (np.array([0.7, 0.3]), np.array([1.2, -0.4])):
    for m in range(2):
        vals = []
        for t in (1e-2, 1e-3, 1e-4):
            pq_ = t * np.array([1.0, 0.0])
            R1 = -2 * even(np.linalg.inv(Dw(pq_)) @ Vw(pq_, p, m) @ np.linalg.inv(Dw(p)), G5)
            vals.append(t * np.linalg.norm(R1, 2))
        print(f"   p={p}, mu={m}: t|R_1(t e1, p)| at t=1e-2,1e-3,1e-4: " + " ".join(f"{v:.5f}" for v in vals))
# control: the R_1 of a GW operator with constant R vanishes identically. Use D_GW = (S_chi^W + 1/2)^{-1} gauged ...
# simplest exact control: any operator D[A] = (S_chi[A] + R0/2)^{-1} with S_chi chiral has R_A = R0; we instead check
# the algebraic identity R_1 = -2[S V S]_even ~ S_chi(p') V_odd R(p)/2 + R(p')/2 V_odd S_chi(p) + S_chi V_even S_chi.
p = np.array([0.7, 0.3]); m = 0; t = 1e-4; pq_ = t * np.array([1.0, 0.0])
S1 = np.linalg.inv(Dw(pq_)); S0 = np.linalg.inv(Dw(p)); V = Vw(pq_, p, m)
odd = lambda M: 0.5 * (M - G5 @ M @ G5)
ev = lambda M: even(M, G5)
parts = {"S_chi(p') V_odd R(p)/2": odd(S1) @ odd(V) @ ev(S0), "S_chi(p') V_even S_chi(p)": odd(S1) @ ev(V) @ odd(S0),
         "R(p')/2 V S": ev(S1) @ odd(V) @ odd(S0) + ev(S1) @ ev(V) @ ev(S0)}
for k_, v in parts.items():
    print(f"   t*|{k_}| = {t*np.linalg.norm(-2*v,2):.5f}")

# ---------------------------------------------------------------- lattice helpers
def links(theta):
    L = theta.shape[0]
    A1 = np.zeros((L, L)); A2 = np.zeros((L, L))
    # U_1(x1,x2) = exp(-i sum_{y2<x2} theta(x1,y2)); U_2(x1,L-1) = exp(i sum_{y1<x1} Phi(y1))
    A1[:, 1:] = -np.cumsum(theta[:, :-1], axis=1)
    Phi = theta.sum(axis=1)
    A2[1:, L - 1] = np.cumsum(Phi[:-1])
    U = np.exp(1j * np.array([A1, A2]))
    P = U[0] * np.roll(U[1], -1, axis=0) * np.conj(np.roll(U[0], -1, axis=1)) * np.conj(U[1])
    assert np.max(np.abs(P - np.exp(1j * theta))) < 1e-9
    return U

def hop(U, m, apbc=True):
    L = U.shape[1]; Vv = L * L
    x1, x2 = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
    y1 = (x1 + (m == 0)) % L; y2 = (x2 + (m == 1)) % L
    u = U[m].copy()
    if apbc and m == 1: u[:, L - 1] *= -1
    return sps.csr_matrix((u.ravel(), ((x1 * L + x2).ravel(), (y1 * L + y2).ravel())), shape=(Vv, Vv))

def gauss(L, c, w):
    x = np.arange(L)
    d1 = (x - c[0] + L / 2) % L - L / 2; d2 = (x - c[1] + L / 2) % L - L / 2
    return np.exp(-(d1[:, None] ** 2 + d2[None, :] ** 2) / (2 * w * w))

print("B. non-perturbative gauged Wilson R_A(x,0), fixed-size Q=0 dipole at distance ~6 from the source")
for L in (96, 192):
    Vv = L * L
    th = 2 * np.pi * 0.3 * (gauss(L, (4, 0), 2.0) / gauss(L, (4, 0), 2.0).sum() - gauss(L, (-4 % L, 0), 2.0) / gauss(L, (-4 % L, 0), 2.0).sum())
    out = {}
    for name, theta in (("free", np.zeros((L, L))), ("dipole", th)):
        U = links(theta)
        D = sps.kron(sps.identity(Vv), 2 * I2)
        for m in range(2):
            T = hop(U, m)
            D = D - 0.5 * (sps.kron(T, I2 - g[m]) + sps.kron(T.conj().T, I2 + g[m]))
        B = np.zeros((2 * Vv, 2), complex); B[:2, :2] = np.eye(2)
        X = spla.splu(D.tocsc()).solve(B)
        G5b = sps.kron(sps.identity(Vv), s3)
        R = X + (G5b @ X) @ s3
        blk = np.abs(R).reshape(Vv, 2, 2).max(axis=(1, 2)).reshape(L, L)
        out[name] = blk
    line = []
    for n in (8, 12, 16, 24, 32, 40, 48):
        if n < L // 2:
            line.append(f"n={n}: free {out['free'][0, n]:.2e} dip {out['dipole'][0, n]:.2e} n*dip {n*out['dipole'][0, n]:.3e}")
    print(f"   L={L} (direction e2, away from the dipole axis):")
    for l in line: print("     " + l)

print("C. BMHV per-mode lattice R_A(khat) in a Q=1 bump (L=64)")
L = 64; Vv = L * L
G5 = np.kron(s3, I2); gh = np.kron(s3, s1); gb = [np.kron(s1, I2), np.kron(s2, I2)]
rho = gauss(L, (32, 32), 3.0); U = links(2 * np.pi * rho / rho.sum())
Ds = None
for m in range(2):
    T = hop(U, m, apbc=False); t_ = 0.5 * sps.kron(T - T.conj().T, gb[m]); Ds = t_ if Ds is None else Ds + t_
for mu in (0.4, 0.1):
    D = (Ds + sps.kron(sps.identity(Vv), 1j * mu * gh)).tocsc()
    src = 30 * L + 30
    B = np.zeros((4 * Vv, 4), complex); B[4*src:4*src+4, :] = np.eye(4)
    X = spla.splu(D).solve(B)
    R = X + (sps.kron(sps.identity(Vv), G5) @ X) @ G5
    H = (-(Ds @ Ds) + mu * mu * sps.identity(4 * Vv)).tocsc()
    Rf = -2j * mu * (sps.kron(sps.identity(Vv), gh) @ spla.splu(H).solve(B))
    blk = np.abs(R).reshape(L, L, 4, 4).max(axis=(2, 3))
    ns = np.arange(6, 28, 2)
    prof = np.array([blk[30, (30 + n) % L] for n in ns])
    rate = -np.polyfit(ns, np.log(prof), 1)[0]
    # also max over all sites at distance >= n in sup norm vs CT bound 2/mu*... envelope
    print(f"   mu={mu}: identity dev {np.max(np.abs(R-Rf))/np.max(np.abs(R)):.1e}; fitted rate {rate:.4f}; asinh mu {np.arcsinh(mu):.4f};"
          f" CT bound ln(1+mu/4) {np.log(1+mu/4):.4f}")
    x1, x2 = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
    d1 = np.abs((x1 - 30 + L / 2) % L - L / 2); d2 = np.abs((x2 - 30 + L / 2) % L - L / 2)
    kap = np.log(1 + mu / 4)
    # CT bound along each axis direction e: |R(x,y)| <= (2/(mu - 2(e^k-1))) e^{-k |e.(x-y)|}; take e = axis of larger component
    bound = 2 / (mu - 2 * (np.exp(kap) - 1)) * np.exp(-kap * np.maximum(d1, d2))
    print(f"      max |R_A|/CT-bound over the lattice = {np.max(blk / bound):.3f}  (must be <= 1)")
