"""Track J: J_m as a function of m by brute-force numerical 4D integration (independent of j1_kernels.wl:
numpy, explicit matrices in a different representation, no Taylor expansion, no symmetric-integration rules).
 (a) O(alpha A): K_mu(p;m,Lambda) = m Int_{|k|<Lambda} tr[g5 S(k+p) g_mu P_R S(k)]   (log divergent x m^2)
 (b) O(alpha A^3): K_{mu nu rho}(p,0,0;m) = -m Int tr[g5 S(k+p) g_mu P_R S(k) g_nu P_R S(k) g_rho P_R S(k)]  (convergent)
Units 1/16 pi^2.  S(q) = (m - i qslash)/(q^2+m^2)."""
import numpy as np
from numpy.polynomial.legendre import leggauss
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
# Dirac-type representation (g4 diagonal), different from the chiral one used in Mathematica
gam = [np.kron(sy, sx), np.kron(sy, sy), np.kron(sy, sz), np.kron(sz, s0)]
g5 = gam[0]@gam[1]@gam[2]@gam[3]; PR = (np.eye(4)+g5)/2
for i in range(4):
    for j in range(4): assert np.allclose(gam[i]@gam[j]+gam[j]@gam[i], 2*(i == j)*np.eye(4))
# Lebedev 14-point rule on S^2 (exact to degree 5)
pts = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
wts = [1/15]*6
for sgn in np.ndindex(2, 2, 2):
    pts.append(tuple((1 if s == 0 else -1)/np.sqrt(3) for s in sgn)); wts.append(3/40)
pts = np.array(pts); wts = np.array(wts)
def kgrid(m, nk, nth, kmax=None):
    """returns k vectors [npts,4] and weights for Int d^4k/(2pi)^4 * 16pi^2 (so that results are in units 1/16pi^2)"""
    x, wx = leggauss(nk); t = 0.5*(x+1); wt = 0.5*wx
    if kmax is None: k = m*t/(1-t); wk = wt*m/(1-t)**2
    else: k = kmax*t; wk = wt*kmax
    c, wc = leggauss(nth)                         # c = cos(theta), measure sin^2 th dth = sqrt(1-c^2) dc
    K, C, P = np.meshgrid(k, c, np.arange(len(pts)), indexing='ij')
    W = (wk[:, None, None]*K**3)*(wc[:, None]*np.sqrt(1-c[:, None]**2))[None, :, :]*wts[None, None, :]
    st = np.sqrt(1-C**2)
    kv = np.stack([K*st*pts[P, 0], K*st*pts[P, 1], K*st*pts[P, 2], K*C], axis=-1).reshape(-1, 4)
    # d^4k = k^3 dk sin^2(th) dth dOmega_2, dOmega_2 = 4 pi * (Lebedev average);  16 pi^2/(2pi)^4 = 1/pi^2
    return kv, (W.reshape(-1)*4*np.pi/np.pi**2)
def S(q, m):
    sl = np.einsum('ni,iab->nab', q, np.array(gam))
    return (m*np.eye(4)[None] - 1j*sl)/(np.einsum('ni,ni->n', q, q)+m*m)[:, None, None]
def K1(P, m, Lam, nk=400, nth=200):
    kv, w = kgrid(m, nk, nth, kmax=Lam); p = np.array([0, 0, 0, P.real if isinstance(P, complex) else P])
    S1, S0 = S(kv+p, m), S(kv, m)
    return np.array([m*np.einsum('n,ab,nbc,cd,nda->', w, g5, S1, gam[mu]@PR, S0) for mu in range(4)])
def K3(P, m, nk=300, nth=160):
    kv, w = kgrid(m, nk, nth); p = np.array([0, 0, 0, P])
    S1, S0 = S(kv+p, m), S(kv, m)
    V = [g@PR for g in gam]; out = np.zeros((4, 4, 4), complex)
    A = np.einsum('ab,nbc->nac', g5, S1)
    for mu in range(4):
        B = np.einsum('nab,bc,ncd->nad', A, V[mu], S0)
        for nu in range(4):
            Cm = np.einsum('nab,bc,ncd->nad', B, V[nu], S0)
            for rho in range(4):
                out[mu, nu, rho] = -m*np.einsum('n,nab,bc,nca->', w, Cm, V[rho], S0)
    return out
f = lambda r: -2 + np.sqrt(1+4/r)*np.log((np.sqrt(1+4/r)+1)/(np.sqrt(1+4/r)-1))   # Int_0^1 dx ln(1+x(1-x) r)
print("== (a) O(alpha A): K_4(P)/P for p=(0,0,0,P); exact (sharp cutoff, Lambda>>m,P): -2i[m^2(ln(Lam^2/m^2)-1) - m^2 f(P^2/m^2)] + surface")
print("   subtracted quantity  R = K_4(P)/P - K_4(P0)/P0 (P0 -> 0) removes the divergent m^2 term; compare with 2i m^2 [f(P^2/m^2)-f(P0^2/m^2)]")
print("   large-m expansion of R: (i/3) P^2 - (i/30) P^4/m^2 + ...   [m^0 coefficient i/3 <-> kernel (i/3) p^2 p_mu]")
ok = True
for Lam in (40.0, 80.0):
    for m in (1.0, 2.0, 4.0):
        P, P0 = 1.0, 0.05
        a = K1(P, m, Lam)[3]/P; b = K1(P0, m, Lam)[3]/P0
        R = a - b; ex = 2j*m*m*(f(P*P/m/m) - f(P0*P0/m/m))
        lead = 1j/3*(P*P-P0*P0)
        print(f"   Lam={Lam:5.0f} m={m}: K4/P = {a:.5f}  [-2i m^2(ln(Lam^2/m^2)-1) = {-2j*m*m*(np.log(Lam**2/m**2)-1):.5f}]  R = {R:.6f}  exact {ex:.6f}  m^0 term {lead:.6f}")
        ok &= abs(R-ex) < 2e-3
print("   -> R is Lambda independent; the cutoff enters only the m^2 x (local, dimension 2) term.", "PASS" if ok else "FAIL")
print("== (b) O(alpha A^3), p1=(0,0,0,P), p2=p3=0: prediction of the m^0 kernel:")
print("   K_{mnr} = (i/3)[d_mn p_r - d_mr p_n + d_nr p_m] - (i/3) eps_{mnr4} P ;  components (4,4,4): i/3 P, (1,1,4): i/3 P, (1,4,1): -i/3 P, (4,1,1): i/3 P, (1,2,3): -i/3 P")
ok2 = True
for m in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0):
    P = 1.0; K = K3(P, m)
    comps = [K[3, 3, 3], K[0, 0, 3], K[0, 3, 0], K[3, 0, 0], K[0, 1, 2]]
    print(f"   m/P={m:5.1f}: " + "  ".join(f"{c.imag:+.5f}i" for c in comps) + f"   max|Re|={max(abs(c.real) for c in comps):.1e}")
    if m >= 30: ok2 &= all(abs(c.imag - t) < 2e-3 for c, t in zip(comps, [1/3, 1/3, -1/3, 1/3, -1/3]))
print("   -> tends to (+1/3,+1/3,-1/3,+1/3,-1/3) i for m >> P, corrections O(P^2/m^2); vanishes for m -> 0.", "PASS" if ok2 else "FAIL")
