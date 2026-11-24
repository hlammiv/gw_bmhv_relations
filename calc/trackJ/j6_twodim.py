"""Track J: two dimensions (chiral Schwinger model and its non-abelian / charged-partner versions).
Delta from kernels_d2.json (units 1/4pi).  Tests: Jackiw-Rajaraman counterterm (trackA eq. Gamma_ct =
(e^2/8pi) sum (c_+ - c_-)^2 A^2), the consistent anomaly, WZ; and a lattice-regulated momentum sum of the
same Jacobian (naive fermions: 4 species, chiralities + - - +), as a second UV treatment."""
import numpy as np, itertools
from jlib import *
rng = np.random.default_rng(11); ker = load_kernels(2); ok = True
def report(name, val, scale, tol=1e-9):
    global ok
    good = abs(val) < tol*max(1.0, abs(scale)); ok &= good
    print(f"[{'PASS' if good else 'FAIL'}] {name}: |lhs|={abs(val):.3e}  (scale {abs(scale):.3e})")
e2 = np.array([[0, 1], [-1, 0]])
print("== kernels (units 1/4pi)")
for chi in ('R', 'L'):
    rows, rhs = [], []
    for _ in range(4):
        p = rng.normal(size=(1, 2))
        for mu in range(2): rows.append([p[0][mu], e2[mu]@p[0]]); rhs.append(keval(ker, 1, chi, (mu,), p))
    c = np.linalg.lstsq(np.array(rows, complex), np.array(rhs), rcond=None)[0]
    print(f"   K^{chi}_mu(p) = ({c[0]:.4f}) p_mu + ({c[1]:.4f}) eps_(mu nu) p_nu")
for chi in ('RL', 'LR'):
    vals = np.array([[keval(ker, 2, chi, (m, n), np.zeros((2, 2))) for n in range(2)] for m in range(2)])
    print(f"   K^{chi}_(mu nu) =", np.round(vals, 6).tolist())
def Dl(a, f, **kw): return Delta(ker, 2, a, f, **kw)
def Deven(a, f): return 0.5*(Dl(a, f)+Dl(a.reflect(0), refl_fields(f)))
def Dodd(a, f): return 0.5*(Dl(a, f)-Dl(a.reflect(0), refl_fields(f)))
N = 3
print("== sterile partner (R-only), non-abelian N=3")
c_ = Cfg(rng, 2, N, order=2); al, be, A = c_.par(), c_.par(), c_.vec(); f = {'R': A}
CJR = lambda g: 0.5*sum(ip(x, x) for x in g['R'])            # (1/4pi) * (1/2) tr A^2 = (1/8pi) tr A^2
report("Delta_even + delta[(1/8pi) Int tr A_mu A_mu] = 0  (Jackiw-Rajaraman a: 0 -> 1)", Deven(al, f) + dirderiv(CJR, f, gauge_var(al, FP(), f), deg=2, radius=1.0), Deven(al, f))
q = sum(e2[m, n]*ip(al, A[n].D(m)) for m in range(2) for n in range(2))
print("   Delta_odd / Int eps_(mu nu) tr[alpha d_mu A_nu] =", Dodd(al, f)/q, "  (units 1/4pi; consistent anomaly, covariant one is twice this)")
report("Delta_odd = -i (1/4pi) eps tr[alpha d_mu A_nu]", Dodd(al, f)/q + 1j, 1)
lhs = Dl(be, f, dfields=gauge_var(al, FP(), f)) - Dl(al, f, dfields=gauge_var(be, FP(), f))
report("WZ: delta_a Delta[b] - delta_b Delta[a] = Delta[-i[a,b]]", lhs - Dl((-1j)*comm(al, be), f), lhs)
print("== partner in a representation L (general R,L)")
aR, aL, bR, bL, R, L = c_.par(), c_.par(), c_.par(), c_.par(), c_.vec(), c_.vec(); f = {'R': R, 'L': L}
CA = lambda g: 0.5*sum(ip(r-l, r-l) for r, l in zip(g['R'], g['L']))
report("Delta_even + delta[(1/8pi) tr (R-L)^2] = 0  (trackA: sum (c_+ - c_-)^2)", Deven(aR-aL, f) + dirderiv(CA, f, gauge_var(aR, aL, f), deg=2, radius=1.0), Deven(aR-aL, f))
lhs = Dl(bR-bL, f, dfields=gauge_var(aR, aL, f)) - Dl(aR-aL, f, dfields=gauge_var(bR, bL, f))
report("WZ, general", lhs - Dl((-1j)*(comm(aR, bR)-comm(aL, bL)), f), lhs)
report("vector-like R=L: Delta_even = 0", Deven(aR-aL, {'R': R, 'L': R}), Deven(aR-aL, f))
qV = sum(e2[m, n]*ip(aR-aL, R[n].D(m) + 0.5j*comm(R[m], R[n])) for m in range(2) for n in range(2))
rV = Dodd(aR-aL, {'R': R, 'L': R})/qV
print("   vector-like R=L=V: Delta_odd / Int eps tr[alpha_A (d_mu V_nu + (i/2)[V_mu,V_nu])] =", rV)
report("vector-like: covariant 2D axial anomaly, coefficient -2i (alpha_A=2 alpha: -2i alpha (1/2pi) F_12 per Dirac fermion)", rV + 2j, 1)

print("== lattice-regulated Jacobian, O(alpha A), momentum sum on an L x L lattice (naive fermion)")
g1 = np.array([[0, 1], [1, 0]], complex); g2 = np.array([[0, -1j], [1j, 0]]); g5 = -1j*g1@g2; PR = (np.eye(2)+g5)/2; gam = [g1, g2]
def Klat(L, m, n):
    k = 2*np.pi*np.arange(L)/L; K1, K2 = np.meshgrid(k, k, indexing='ij'); p = 2*np.pi*np.array(n)/L
    def S(q1, q2):
        den = m*m + np.sin(q1)**2 + np.sin(q2)**2
        return (m*np.eye(2)[None, None] - 1j*(np.sin(q1)[..., None, None]*g1 + np.sin(q2)[..., None, None]*g2))/den[..., None, None]
    S1, S0 = S(K1+p[0], K2+p[1]), S(K1, K2)
    out = []
    for mu, kk in enumerate((K1, K2)):
        c = np.cos(kk + p[mu]/2)
        out.append(m*np.einsum('xy,ab,xybc,cd,xyda->', c, g5, S1, gam[mu]@PR, S0)/L**2)
    return np.array(out)*4*np.pi, p
print("   prediction: 4 species x even part of the continuum kernel = -4i p_mu ; odd part cancels.  (need p << m << 1)")
for L, m, n in [(512, 0.4, (1, 2)), (1024, 0.2, (1, 2)), (2048, 0.1, (1, 2)), (4096, 0.05, (1, 2))]:
    K, p = Klat(L, m, n)
    print(f"   L={L} m={m} p={np.round(p, 5)}: K_lat/p = {np.round(K/p, 5)}   (p/m = {np.linalg.norm(p)/m:.3f})")
    last = K/p
report("lattice: K_lat_mu -> -4i p_mu at the smallest m (deviation ~ m^2)", np.abs(last + 4j).max(), 1, tol=1e-2)
print("ALL PASS" if ok else "SOME FAILED")
