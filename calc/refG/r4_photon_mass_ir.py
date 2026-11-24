"""Referee G, script 4: infrared-regulator dependence of the author's photon-mass coefficient K (g4, part B).
K(m) = d^2/dA^2 int_p ln|det M(p;A)|, free-partner (ungauged) Wilson term W(p) = m + sum(1-cos p), own implementation
(analytic second derivative by finite differences on a fine grid, 2D and 4D chiral case).
Question: does K have a finite m -> 0 limit (so that 'photon mass ~ e^2/a^2' is a regulator-independent statement)?"""
import numpy as np
def K2d(m, N, h=1e-3):
    n = (np.arange(N) + 0.5) * 2 * np.pi / N; p1, p2 = np.meshgrid(n, n, indexing='ij')
    W = m + 2 - np.cos(p1) - np.cos(p2)
    f = lambda a: np.mean(np.log(np.abs(W ** 2 - (1j * np.sin(p1 + a) + np.sin(p2)) * (1j * np.sin(p1) - np.sin(p2)))))
    return (f(h) + f(-h) - 2 * f(0)) / h ** 2
def K4d(m, N, h=1e-3):
    # 4D chiral: det of [[W, C(p+a)],[C'(p), W]] with C = i s4 + sigma.s (2x2), C' = i s4 - sigma.s:  det = det(W^2 - C(p+a) C'(p))
    n = (np.arange(N) + 0.5) * 2 * np.pi / N; P = np.meshgrid(n, n, n, n, indexing='ij')
    W = m + 4 - sum(np.cos(q) for q in P)
    sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0 + 0j, -1])]
    def f(a):
        s = [np.sin(P[0] + a)] + [np.sin(q) for q in P[1:]]; s0 = [np.sin(q) for q in P]
        C = 1j * s[3][..., None, None] * np.eye(2) + sum(s[i][..., None, None] * sig[i] for i in range(3))
        Cp = 1j * s0[3][..., None, None] * np.eye(2) - sum(s0[i][..., None, None] * sig[i] for i in range(3))
        return np.mean(np.log(np.abs(np.linalg.det(W[..., None, None] ** 2 * np.eye(2) - C @ Cp))))
    return (f(h) + f(-h) - 2 * f(0)) / h ** 2
print("2D chiral, free partner:  m, K(N=256), K(N=512)")
for m in (0.2, 0.1, 0.05, 0.025, 0.0125):
    print(f"   {m:7.4f}  {K2d(m, 256):+.6f}  {K2d(m, 512):+.6f}")
print("4D chiral, free partner:  m, K(N=16), K(N=24)")
for m in (0.2, 0.1, 0.05):
    print(f"   {m:7.4f}  {K4d(m, 16):+.6f}  {K4d(m, 24):+.6f}")
