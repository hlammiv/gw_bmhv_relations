"""Referee R1, script 3 (independent; no imports from calc/trackR1).
Chiu family D' = D_ov (1 + X D_ov)^{-1}, X = (r(-Lap[U]) - 1)/2 (spin identity), on a 2D U(1) torus with a Q = 1 Gaussian flux of
width w on L = 8w (antiperiodic in direction 2).  Classes weaker than C1: own Gevrey cut-out (C2), C3s, C3u, C5'.
Measured: GW residual, s_min(1 + X D_ov), index -1/2 Tr g5 R' D', density q = -1/2 tr[g5 R'D'](x,x):
  dq  = sum_x |q - q_ov|,  dF = sum_x |q - sgn * thetabar/2pi|  (thetabar: mean of the 4 plaquettes at the site; sgn = index).
Also the tautological Wilson density (sum must be 0).
"""
import sys
import numpy as np

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex); I2 = np.eye(2)

def links(theta):
    L = theta.shape[0]
    A1 = np.zeros((L, L)); A2 = np.zeros((L, L))
    A1[:, 1:] = -np.cumsum(theta[:, :-1], axis=1)
    Phi = theta.sum(axis=1); A2[1:, L - 1] = np.cumsum(Phi[:-1])
    U = np.exp(1j * np.array([A1, A2]))
    P = U[0] * np.roll(U[1], -1, axis=0) * np.conj(np.roll(U[0], -1, axis=1)) * np.conj(U[1])
    assert np.max(np.abs(P - np.exp(1j * theta))) < 1e-9
    return U

def hopd(U, m):
    L = U.shape[1]; V = L * L; T = np.zeros((V, V), complex)
    for x1 in range(L):
        for x2 in range(L):
            y1, y2 = (x1 + (m == 0)) % L, (x2 + (m == 1)) % L
            u = U[m, x1, x2] * (-1 if (m == 1 and x2 == L - 1) else 1)
            T[x1 * L + x2, y1 * L + y2] = u
    return T

def smooth_step(x):
    x = np.clip(x, 0, 1)
    f = lambda y: np.where(y > 0, np.exp(-1 / np.maximum(y, 1e-300)), 0.0)
    return f(x) / (f(x) + f(1 - x))

classes = [("C2 Gevrey cut-out (r=0 for s<0.5)", lambda s: smooth_step((s - 0.5) / 1.5)),
           ("C3s 1+sqrt(s)/2", lambda s: 1 + np.sqrt(np.maximum(s, 0)) / 2),
           ("C3u 1+1/(2sqrt s)", lambda s: 1 + 1 / (2 * np.sqrt(s))),
           ("C5' 1+1/(4s)", lambda s: 1 + 1 / (4 * s))]

ws = [float(a) for a in sys.argv[1:]] or [1.5, 3.0]
for w in ws:
    L = int(round(8 * w)); V = L * L
    x = np.arange(L); d = (x - L / 2 + L / 2) % L - L / 2
    rho = np.exp(-(d[:, None] ** 2 + d[None, :] ** 2) / (2 * w * w)); theta = 2 * np.pi * rho / rho.sum()
    U = links(theta)
    tb = (theta + np.roll(theta, 1, 0) + np.roll(theta, 1, 1) + np.roll(np.roll(theta, 1, 0), 1, 1)).ravel() / 4
    T = [hopd(U, m) for m in range(2)]
    G5 = np.kron(np.eye(V), s3)
    DW = np.kron(np.eye(V), 2 * I2) - sum(0.5 * (np.kron(T[m], I2 - [s1, s2][m]) + np.kron(T[m].conj().T, I2 + [s1, s2][m])) for m in range(2))
    H = G5 @ (DW - np.eye(2 * V))
    e, Wv = np.linalg.eigh(H); Dov = np.eye(2 * V) + G5 @ ((Wv * np.sign(e)) @ Wv.conj().T); del Wv, H
    qd = lambda M: -0.5 * np.einsum("ii->i", G5 @ M).reshape(V, 2).sum(1).real
    qov = qd(Dov); idx_ov = qov.sum()
    sg = np.sign(idx_ov)
    print(f"w={w} L={L}: overlap index {idx_ov:+.6f}; dF(overlap) = {np.abs(qov - sg*tb/(2*np.pi)).sum():.3e}")
    Lap = 4 * np.eye(V) - sum(T[m] + T[m].conj().T for m in range(2))
    el, vl = np.linalg.eigh(Lap); print(f"   spec(-Lap[U]) in [{el.min():.4f}, {el.max():.4f}]")
    for name, rf in classes:
        Rp = np.kron((vl * rf(el)) @ vl.conj().T, I2)
        A = np.eye(2 * V) + 0.5 * (Rp - np.eye(2 * V)) @ Dov
        smin = np.linalg.svd(A, compute_uv=False).min()
        Dp = Dov @ np.linalg.inv(A)
        gw = np.abs(G5 @ Dp + Dp @ G5 - Dp @ G5 @ Rp @ Dp).max()
        q = qd(Rp @ Dp)
        print(f"   {name:34s} smin(1+XDov)={smin:.3e} GWres={gw:.1e} index={q.sum():+.6f} "
              f"dq={np.abs(q-qov).sum():.3e} dF={np.abs(q-sg*tb/(2*np.pi)).sum():.3e} ||R'||={np.abs(rf(el)).max():.3f}")
        del Rp, A, Dp
    # tautological Wilson
    S = np.linalg.inv(DW); RA = S + G5 @ S @ G5
    qW = qd(RA @ DW)
    near = (np.abs(d)[:, None] ** 2 + np.abs(d)[None, :] ** 2 <= 16).ravel()
    print(f"   tautological Wilson: total {qW.sum():+.2e}; sum within r<=4: {qW[near].sum():+.4f}; flux/2pi there {tb[near].sum()/(2*np.pi):.4f};"
          f" smallest |eig D_W| {np.abs(np.linalg.eigvals(DW)).min():.3e}")
    del S, RA, DW, Dov
