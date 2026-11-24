"""C4: charge mismatch imposed by hand (Y_R on even forms, Y_L on odd forms, Y_LR on the transverse vertex),
the BMHV benchmark, off-forward and at general xi, with the defect.  Units i e^2 (4pi)^(-2-n/2).

R^mu(p', p; khat_e) = Lambda^mu_Y - Lambda^mu_Y|_{external probe charge -> Y_R 1}.
At khat_e = 0 the second term obeys the Ward identity with Y_R Sigma_Y exactly (Y_R 1 commutes with DD), so
k_mu R^mu is the whole Ward-identity breaking, and R^mu(p, p) = (L1 - Y_R A) gamma^mu + ... (b1/b4 definition).
 (a) finite-n check of the full integration against b4's independent 1D integrals at p' = p, n = -1:
       R_F = (Y_L - Y_R)[Y_R^2 l_F4 + Y_LR^2 l_XT],  R_G (per -(1-xi)) = (Y_L - Y_R) Y_R^2 l_xi  (Y_LR = 0).
 (b) the remainder is exactly proportional to the explicit n at khat_e = 0 (h0 = 0 at every rho, checked at rho = 0.3, 2),
     so R(n -> 0) = -2 h1(rho -> 0): a UV (local, omega-independent) quantity.  Evaluated off-forward, omega = 0.3, 1, 5.
     Benchmark: Y_LR = 0 gives (5+xi)/6 (Y_R - Y_L) Y_R^2 gamma^mu (2411.02543 Sec. 6.1).  New: general Y_LR at general xi,
     R -> (Y_R - Y_L)[Y_R^2 + Y_LR^2 - (1-xi)(Y_R - Y_LR)^2/6] gamma^mu.
 (c) khat_e != 0 (exploratory): UV part -2 h1 and whether h0 vanishes at rho -> 0; the h0 part is then a convergent
     n = 0 integral (non-local in khat_e and p), computed and reported.  This is outside the BMHV setting (external
     momenta 4D) and the tree-level transverse Ward identity is itself broken for Y_L != Y_R.
"""
import sys, os, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'trackF2'))
warnings.filterwarnings('ignore')
import numpy as np
import tf3_vertex as V, tf3_integrate as Ig, tf3_uv as U, tf3_dirac as Dd
from tf2_pt import tau as tau2, int_xT

ok = True
def check(name, good):
    global ok
    ok &= bool(good); print(f"   {name}: {'OK' if good else 'FAIL'}", flush=True)
def fmt(c): return '[' + ' '.join(f'{x:+.6f}' for x in np.real(c)) + ']'
def kin(p2, pp2, pdp):
    p = np.array([0, 0, 0, np.sqrt(p2)]); a = pdp / np.sqrt(p2); b = np.sqrt(pp2 - a * a)
    return p, np.array([0, b * 0.6, b * 0.8, a])

YRv, YLv, YLRv = 0.83, 0.37, 0.61
def combos(w, kk, n, YLR=YLRv):
    a = dict(w=w, kk=kk, n=n, YR=YRv, YL=YLv, YLR=YLR); b = dict(a, YL=YRv)
    return [(1, a), (-1, b)]
TM = V.vertex_terms('mu', charges=True)

print("(a) finite n = -1, p' = p, khat_e = 0: full integration vs b4's 1D integrals")
p = np.array([0.3, -0.5, 0.6, 0.5477225575]); p /= np.linalg.norm(p)
from tf2_common import sl, GAM, PR
P = sl(p)
Bm = np.array([np.concatenate([(GAM[m] @ PR).ravel() for m in range(4)]), np.concatenate([(p[m] * P @ PR).ravel() for m in range(4)])]).T
proj = lambda Ms: np.linalg.lstsq(Bm, np.concatenate([(Ms[m] @ PR).ravel() for m in range(4)]), rcond=None)[0].real
def l_b4(n, w):
    p2 = 1.0
    def fF4(x, T):
        s, t = x * T, (1 - x) * T; u = np.exp(-2 * w * t); ta = tau2(t, w); E = np.exp(-x * (1 - x) * T * p2)
        return T * t * T**-2 * E * (s + ta)**(-n / 2) * u / (s + ta)
    def fXT(x, T):
        s, t = x * T, (1 - x) * T; u = np.exp(-2 * w * t); ta = tau2(t, w); E = np.exp(-x * (1 - x) * T * p2)
        return T * t * T**-2 * E * (s + ta)**(-n / 2) * u * (1 / T + s * s * p2 / T**2)
    def fxi(x, T):
        s, t = x * T, (1 - x) * T; u = np.exp(-2 * w * t); ta = tau2(t, w); E = np.exp(-x * (1 - x) * T * p2)
        return T * s * t * T**-2 * E * (s + ta)**(-n / 2) * u / (2 * (s + ta)) * ((1 - x)**2 * p2 + 1 / T)
    return [n * int_xT(f, vmin=-90.0) for f in (fF4, fXT, fxi)]
n0, w0 = -1.0, 1.0
lF, lX, lxi = l_b4(n0, w0)
N = V.Numeric(TM, p, p, 'vertex')
F, G = Ig.vertex_integrate(N, combos(w0, 0.0, n0), vlo=-60, vhi=40)
cF, cG = proj(F)[0], proj(G)[0]
predF = (YLv - YRv) * (YRv**2 * lF + YLRv**2 * lX)
print(f"   R_F gamma^mu coefficient = {cF:+.9f},  b4: (Y_L-Y_R)[Y_R^2 l_F4 + Y_LR^2 l_XT] = {predF:+.9f}")
check("Feynman remainder at n = -1 agrees with b4 (1e-6)", abs(cF - predF) < 1e-6)
F0, G0 = Ig.vertex_integrate(N, combos(w0, 0.0, n0, YLR=0.0), vlo=-60, vhi=40)
predG = (YLv - YRv) * YRv**2 * lxi
print(f"   R_G (Y_LR = 0) gamma^mu coefficient = {proj(G0)[0]:+.9f},  b4: (Y_L-Y_R) Y_R^2 l_xi = {predG:+.9f}")
check("gauge remainder (Y_LR = 0) at n = -1 agrees with b4 (1e-6)", abs(proj(G0)[0] - predG) < 1e-6)

print("\n(b) khat_e = 0, off-forward: remainder = n x (...) exactly; n -> 0 limit from the UV coefficient")
dYR = (YRv - YLv)
for kv in ((1.0, 1.3, 0.8), (1.0, 2.0, 0.3)):
    p, pp = kin(*kv); pr = Dd.Projector(p, pp); N = V.Numeric(TM, p, pp, 'vertex')
    for w in (0.3, 1.0, 5.0):
        h0max = 0
        for rho in (0.3, 2.0):
            o = U.vertex_h(N, combos(w, 0.0, 0), rho)
            h0max = max(h0max, max(np.max(np.abs(o[k][m])) for k in ('F0', 'G0') for m in range(4)))
        res = {}
        for YLR in (0.0, YLRv, -YLRv):
            o, spr = U.vertex_uv(N, combos(w, 0.0, 0, YLR=YLR))
            res[YLR] = {k: -2 * pr(o[k])[0].real for k in ('F1', 'G1')}
        # R = (Y_R - Y_L)[a Y_R^2 + b Y_R Y_LR + c Y_LR^2]  (polynomial of degree 2 in Y_LR)
        dec = {}
        for k in ('F1', 'G1'):
            a = res[0.0][k] / (dYR * YRv**2)
            b = (res[YLRv][k] - res[-YLRv][k]) / (2 * YLRv) / (dYR * YRv)
            c = ((res[YLRv][k] + res[-YLRv][k]) / 2 - res[0.0][k]) / YLRv**2 / dYR
            dec[k] = (a, b, c)
        print(f"   kin {kv} w={w}: max|h0| at rho = 0.3, 2: {h0max:.1e}")
        for k, lab in (('F1', 'Feynman'), ('G1', 'gauge (per -(1-xi))')):
            a, b, c = dec[k]
            print(f"      {lab}: coefficients of (Y_R-Y_L) x [Y_R^2, Y_R Y_LR, Y_LR^2]: gamma^mu {a[0]:+.7f} {b[0]:+.7f} {c[0]:+.7f};"
                  f"  other structures max {max(np.max(np.abs(x[1:])) for x in (a, b, c)):.1e}")
        e0 = np.zeros(6); e0[0] = 1
        aF, bF, cF = dec['F1']; aG, bG, cG = dec['G1']
        good = (h0max < 1e-10 and np.max(np.abs(aF - e0)) < 1e-5 and np.max(np.abs(aG - e0 / 6)) < 1e-5)
        check("Y_LR = 0: R -> [1 - (1-xi)/6] (Y_R-Y_L) Y_R^2 gamma^mu = (5+xi)/6 (Y_R-Y_L) Y_R^2 gamma^mu, all structures", good)
        good2 = (np.max(np.abs(bF)) < 1e-5 and np.max(np.abs(cF - e0)) < 1e-5 and np.max(np.abs(bG + e0 / 3)) < 1e-5
                 and np.max(np.abs(cG - e0 / 6)) < 1e-5)
        check("general Y_LR: R -> (Y_R-Y_L)[Y_R^2 + Y_LR^2 - (1-xi)(Y_R-Y_LR)^2/6] gamma^mu", good2)

print("\n(c) khat_e != 0 (exploratory, outside BMHV kinematics)")
p, pp = kin(1.0, 1.3, 0.8); pr = Dd.Projector(p, pp); N = V.Numeric(TM, p, pp, 'vertex')
for w, kk in ((1.0, 1.0), (5.0, 2.0)):
    o, spr = U.vertex_uv(N, combos(w, kk, 0))
    h0 = {k: pr(o[k])[0].real for k in ('F0', 'G0')}; h1 = {k: -2 * pr(o[k])[0].real / np.exp(-kk / 2) for k in ('F1', 'G1')}
    print(f"   w={w} kk={kk}: h0(rho->0) F {fmt(h0['F0'])} G {fmt(h0['G0'])};  -2 h1 e^{{kk/2}}: F {fmt(h1['F1'])} G {fmt(h1['G1'])}")
    o2 = U.vertex_h(N, combos(w, kk, 0), 0.5)
    print(f"      h0 at rho = 0.5 (F, gamma^mu): {pr(o2['F0'])[0].real[0]:+.6f}  -> the remainder is no longer pure n x 1/n")
    Fh, Gh = Ig.vertex_integrate(N, combos(w, kk, 0.0), vlo=-30, vhi=25)
    print(f"      n = 0 integral of the h0 part (non-local, finite): F {fmt(pr(Fh)[0])}  G {fmt(pr(Gh)[0])}")
    check("no pole in the remainder at khat_e != 0 (h0 -> 0 at rho -> 0)",
          max(np.max(np.abs(h0[k])) for k in h0) < 1e-5)

print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
