# Monte Carlo test of wg.avg_monomial (exact in eta) in integer dimension d=8 (N=7, m=4)
import numpy as np, sympy as sp, sys
sys.path.insert(0, "/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7"); import wg
rng = np.random.default_rng(7)
d = 8; etav = 0.3
p = np.zeros(d); p[0] = np.sqrt(1-etav); p[7] = np.sqrt(etav)
hat = np.zeros(d); hat[4:] = 1
k1 = rng.normal(size=d); k2 = rng.normal(size=d)
def basis_perp():
    Z = rng.normal(size=(d, d)); Z[:, 0] = p
    Q, _ = np.linalg.qr(Z); return Q[:, 1:]  # columns span p-perp
B0 = basis_perp()
a1, a2 = k1@p, k2@p
x1, x2 = k1 - a1*p, k2 - a2*p
c1, c2 = B0.T@x1, B0.T@x2   # coordinates in p-perp
mons = [(1,0,0,0,0),(0,1,0,0,0),(1,0,1,0,0),(0,0,0,1,1),(0,2,0,0,0),(1,0,0,2,0),(2,0,0,0,0),(0,1,1,1,0),(1,1,0,0,1),(0,0,0,2,2),(2,1,0,0,0),(1,0,0,1,1),(0,0,3,0,0)]
M = 4000000
acc = np.zeros(len(mons)); acc2 = np.zeros(len(mons))
for it in range(M//2000):
    Z = rng.normal(size=(2000, d-1, d-1))
    Qs, R = np.linalg.qr(Z)
    Qs = Qs*np.sign(np.diagonal(R, axis1=1, axis2=2))[:, None, :]
    y1 = np.einsum('nij,j->ni', Qs, c1)@B0.T; y2 = np.einsum('nij,j->ni', Qs, c2)@B0.T
    K1 = a1*p + y1; K2 = a2*p + y2
    h = lambda u, w: (u*w*hat).sum(-1)
    ph = p*hat
    H11, H12, H22 = h(K1, K1), h(K1, K2), h(K2, K2)
    P1, P2 = (K1*ph).sum(-1), (K2*ph).sum(-1)
    for i, (e11, e12, e22, e1, e2) in enumerate(mons):
        v = H11**e11*H12**e12*H22**e22*P1**e1*P2**e2
        acc[i] += v.sum(); acc2[i] += (v**2).sum()
mean = acc/M; err = np.sqrt(acc2/M - mean**2)/np.sqrt(M)
subs = {wg.ep: -2, wg.eta: etav, wg.al[1]: a1, wg.al[2]: a2, sp.Symbol('G11'): x1@x1, sp.Symbol('G12'): x1@x2, sp.Symbol('G22'): x2@x2}
for i, mo in enumerate(mons):
    ex = float(wg.avg_monomial(*mo, order=12).subs(subs))
    print(mo, 'exact %.6f  MC %.6f +- %.6f  pull %.2f' % (ex, mean[i], err[i], (ex-mean[i])/err[i]))
