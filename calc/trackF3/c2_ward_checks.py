"""C2: validation of the integrated machinery (tf3_vertex + tf3_integrate) at finite n.

 (a) Sigma_00: A_F against b2's proper-time numbers (n = -1, -0.5; omega = p^2 = 1), gauge part against
     the DR identity A_F^DR = A_xi^DR per unit (1-xi) (Landau gauge zero, referee r1).
 (b) zero transfer, khat_e = 0, p' = p: Lambda^mu = gamma^mu L1 + 2 p^mu pslash L2 with L1 = A, L2 = A'
     (Feynman and gauge parts separately; A' by finite difference).
 (c) NEW: integrated Ward identity at khat_e != 0, p' != p (bulk photon Ke = (p'-p, khat_e)):
        k_mu Lambda^mu + khat_e,a Lambda^a = -i <0| E_e Sigma~(p) - Sigma~(p') E_e |0>    (L units, Sigma~ in e^2(4pi)^(-2-n/2))
     Left side: two vertex integrals (gamma^mu probe and khat_e.c probe, three proper times);
     right side: self-energy column folded with E(khat_e) (two proper times).  Different integrals; must agree.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import tf3_vertex as V, tf3_integrate as Ig
from tf2_common import sl, GAM, PR

ok = True
def report(name, val, ref, tol):
    global ok
    d = np.max(np.abs(np.asarray(val) - np.asarray(ref))); good = bool(d < tol); ok &= good
    print(f"   {name}: {np.round(val, 9)} vs {np.round(ref, 9)}  dev {d:.1e}  {'OK' if good else 'FAIL'}", flush=True)

FINE = dict(vlo=-60, vhi=45, width=1.0, tailw=2.0)
def par(w, kk, n): return dict(w=w, kk=kk, n=n, YR=1, YL=1, YLR=1)

p = np.array([0.3, -0.5, 0.6, 0.5477225575]); p /= np.linalg.norm(p)
def Asig(pv, pr, grid=FINE):
    N = V.Numeric(V.sigma_terms(charges=False), pv, 0 * pv, 'sigma')
    F, G = Ig.sigma_integrate(N, [(1, pr)], **grid)
    P = sl(pv); return (np.trace(F @ P) / 4 / (pv @ pv) / (-1j)).real, (np.trace(G @ P) / 4 / (pv @ pv) / (-1j)).real

print("(a) Sigma_00")
report("A_F(n=-1, w=1) vs b2 3.8428557629", Asig(p, par(1.0, 0, -1.0))[0], 3.8428557629, 1e-7)
report("A_F(n=-0.5, w=1) vs b2 4.93814201", Asig(p, par(1.0, 0, -0.5))[0], 4.93814201, 3e-6)
aF, aG = Asig(p, par(1e-9, 0, -1.0))
report("DR (w -> 0): Feynman part = gauge part per unit (1-xi)  [A^DR = xi A_F^DR]", aF, aG, 1e-7)

print("(b) zero transfer, khat_e = 0, p' = p, n = -1, w = 1")
pr = par(1.0, 0.0, -1.0)
N = V.Numeric(V.vertex_terms('mu', charges=False), p, p, 'vertex')
F, G = Ig.vertex_integrate(N, [(1, pr)])
P = sl(p)
Bm = np.array([np.concatenate([(GAM[m] @ PR).ravel() for m in range(4)]), np.concatenate([(p[m] * P @ PR).ravel() for m in range(4)])]).T
def proj(Ms):
    v = np.concatenate([(Ms[m] @ PR).ravel() for m in range(4)]); return np.linalg.lstsq(Bm, v, rcond=None)[0].real
a0 = Asig(p, pr, {}); ap = Asig(p * 1.001, pr, {}); am = Asig(p * 0.999, pr, {})
dA = [(x - y) / (1.001**2 - 0.999**2) for x, y in zip(ap, am)]
for lab, M, i in (("Feynman", F, 0), ("gauge", G, 1)):
    c = proj(M)
    report(f"{lab}: (L1, L2) vs (A, 2 dA/dp^2)", c, [a0[i], 2 * dA[i]], 2e-5)

print("(c) Ward identity at khat_e != 0, p' != p (integrated, finite n)")
for (pp, kk, w, n) in ((np.array([0.1, -0.2, 0.9, 0.3]), 0.6, 1.0, -1.0), (np.array([-0.4, 0.3, 0.2, 0.8]), 1.7, 0.4, -0.7)):
    pr = par(w, kk, n); k = pp - p
    Nm = V.Numeric(V.vertex_terms('mu', charges=False), p, pp, 'vertex')
    Nk = V.Numeric(V.vertex_terms('khat', charges=False), p, pp, 'vertex')
    Fm, Gm_ = Ig.vertex_integrate(Nm, [(1, pr)]); Fk, Gk = Ig.vertex_integrate(Nk, [(1, pr)])
    Nl = V.Numeric(V.sigma_terms('left', charges=False), p, 0 * p, 'sigma')
    Nr = V.Numeric(V.sigma_terms('right', charges=False), pp, 0 * pp, 'sigma')
    Fl, Gl = Ig.sigma_integrate(Nl, [(1, pr)], **FINE); Fr, Gr = Ig.sigma_integrate(Nr, [(1, pr)], **FINE)
    for lab, Lm, Lk, Sl, Sr in (("Feynman", Fm, Fk, Fl, Fr), ("gauge", Gm_, Gk, Gl, Gr)):
        lhs = (sum(k[m] * Lm[m] for m in range(4)) + Lk[0]) @ PR
        rhs = -1j * (Sl - Sr) @ PR
        scale = np.max(np.abs(rhs))
        print(f"   kk={kk} w={w} n={n} {lab}: |k.Lambda^mu| = {np.max(np.abs(sum(k[m]*Lm[m] for m in range(4)) @ PR)):.4f},"
              f" |khat.Lambda^a| = {np.max(np.abs(Lk[0] @ PR)):.4f}, |rhs| = {scale:.4f}")
        report(f"   {lab}: max|lhs - rhs| / |rhs|", np.max(np.abs(lhs - rhs)) / scale, 0.0, 2e-6)

print("(d) mismatch Y_L != Y_R at khat_e = 0, p' != p, n = -1: the same Ward test detects the breaking,")
print("    lhs - rhs = k.Lambda_Y - (-i) Y_R [Sigma~_Y(p) - Sigma~_Y(p')]  must equal  k.R,  R = Lambda_Y - Lambda_Y|probe->Y_R")
YRv, YLv, YLRv = 0.83, 0.37, 0.61
pp = np.array([0.1, -0.2, 0.9, 0.3]); k = pp - p
prY = dict(w=1.0, kk=0.0, n=-1.0, YR=YRv, YL=YLv, YLR=YLRv); prR = dict(prY, YL=YRv)
Nm = V.Numeric(V.vertex_terms('mu', charges=True), p, pp, 'vertex')
FY, GY = Ig.vertex_integrate(Nm, [(1, prY)]); FR, GR = Ig.vertex_integrate(Nm, [(1, prY), (-1, prR)])
Ns1 = V.Numeric(V.sigma_terms(charges=True), p, 0 * p, 'sigma'); Ns2 = V.Numeric(V.sigma_terms(charges=True), pp, 0 * pp, 'sigma')
F1, G1 = Ig.sigma_integrate(Ns1, [(1, prY)], **FINE); F2, G2 = Ig.sigma_integrate(Ns2, [(1, prY)], **FINE)
for lab, LY, LR, S1, S2 in (("Feynman", FY, FR, F1, F2), ("gauge", GY, GR, G1, G2)):
    lhs = sum(k[m] * LY[m] for m in range(4)) @ PR
    rhs = -1j * YRv * (S1 - S2) @ PR
    kR = sum(k[m] * LR[m] for m in range(4)) @ PR
    print(f"   {lab}: |lhs - rhs| = {np.max(np.abs(lhs - rhs)):.5f} (nonzero: breaking), |k.R| = {np.max(np.abs(kR)):.5f}")
    sc = np.max(np.abs(lhs))   # quadrature accuracy is relative to the size of the integrals, as in (c)
    print(f"      |lhs| = {sc:.4f};  max|(lhs - rhs) - k.R| / |k.R| = {np.max(np.abs(lhs - rhs - kR)) / np.max(np.abs(kR)):.1e}")
    report(f"   {lab}: max|(lhs - rhs) - k.R| / |lhs|", np.max(np.abs(lhs - rhs - kR)) / sc, 0.0, 2e-6)

print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
