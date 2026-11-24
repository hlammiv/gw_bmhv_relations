"""Referee, Track J, claims 2-3: own large-mass expansion of the Jacobian kernels (no Mathematica, no sympy).
   K^{chi}_{mu1..mun}(p1..pn) = i m (-i)^n Int d^4k/(2pi)^4 tr[ g5 S(k+P1) g_mu1 P_chi1 S(k+P2) ... g_mun P_chin S(k) ],
   S(q) = (i qslash + m)^-1 = (m - i qslash)/(q^2+m^2),  P_j = p_j+...+p_n.     Units 1/16 pi^2.
Method (different from the author's Taylor expansion of rational functions in Mathematica):
   S(k+P) = S(k) sum_j (-i Pslash S(k))^j  (geometric series, exact), numerators kept as dense polynomial arrays in k
   (numerical complex coefficients), exact angular averaging, radial integrals in closed form.
   Divergent radial integrals are done with a sharp cutoff |k|<Lambda (closed form), so the m^2 ln Lambda terms are obtained too.
External momenta are random numbers; the result is compared component by component with the note's formulas."""
import numpy as np, itertools
from math import gamma as G, log
rng = np.random.default_rng(77)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex); e2 = np.eye(2)
# yet another representation (neither the author's Mathematica one nor his numpy one)
gam = [np.kron(s3, s1), np.kron(s3, s2), np.kron(s3, s3), np.kron(s1, e2)]
g5 = gam[0]@gam[1]@gam[2]@gam[3]
for a in range(4):
    for b in range(4): assert np.allclose(gam[a]@gam[b]+gam[b]@gam[a], 2*(a == b)*np.eye(4))
assert np.allclose(g5@g5, np.eye(4)) and np.allclose(g5, g5.conj().T)
eps = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    eps[p] = np.linalg.det(np.eye(4)[list(p)])
assert abs(np.trace(g5@gam[0]@gam[1]@gam[2]@gam[3]) - 4) < 1e-12        # tr g5 g1 g2 g3 g4 = +4 (author's convention)
PROJ = {'R': (np.eye(4)+g5)/2, 'L': (np.eye(4)-g5)/2}
DEG = 8
class PM:
    """4x4 matrix whose entries are polynomials in k (dense coefficient array c[a,b,c,d,i,j])"""
    def __init__(s, c=None):
        s.c = np.zeros((DEG+1,)*4+(4, 4), complex) if c is None else c
    @staticmethod
    def const(M):
        r = PM(); r.c[0, 0, 0, 0] = M; return r
    def mulconst(s, M): return PM(s.c@M)
    def mulN(s, m):
        """right-multiply by N(k) = m - i kslash"""
        out = m*s.c.copy()
        for mu in range(4):
            sh = np.roll(s.c, 1, axis=mu)
            idx = [slice(None)]*6; idx[mu] = 0; sh[tuple(idx)] = 0
            out = out + sh@(-1j*gam[mu])
        return PM(out)
    def trace(s): return np.einsum('abcdii->abcd', s.c)
def dfact(n): return 1 if n <= 0 else n*dfact(n-2)
def radial(s, N, m, Lam):
    """Int_0^{Lam^2} du u^(s+1)/(u+m^2)^N  (= 16 pi^2 Int d^4k/(2pi)^4 (k^2)^s/(k^2+m^2)^N); Lam=None -> infinite (must converge)"""
    if N - s - 2 > 0 and Lam is None:
        return m**(2*(s+2-N))*G(s+2)*G(N-s-2)/G(N)
    assert Lam is not None, f"divergent radial integral s={s} N={N} without cutoff"
    # closed form by substitution v = u + m^2: sum_j C(s+1,j) (-m^2)^(s+1-j) Int v^(j-N) dv
    from math import comb
    tot = 0.0; a, b = m*m, Lam*Lam + m*m
    for j in range(s+2):
        c = comb(s+1, j)*(-m*m)**(s+1-j); pw = j - N
        tot += c*(log(b/a) if pw == -1 else (b**(pw+1) - a**(pw+1))/(pw+1))
    return tot
def integrate(tr, N, m, Lam=None):
    tot = 0j
    for idx in zip(*np.nonzero(np.abs(tr) > 1e-14)):
        if any(i % 2 for i in idx): continue
        s = sum(idx)//2
        ang = np.prod([dfact(i-1) for i in idx])/np.prod([4+2*j for j in range(s)]) if s > 0 else 1.0
        tot += tr[idx]*ang*radial(s, N, m, Lam)
    return tot
def slash(p): return sum(p[mu]*gam[mu] for mu in range(4))
def kernel(chis, ps, order, m, Lam=None):
    """term of total order `order` in the external momenta; returns array [4]*n"""
    n = len(chis); Ps = [np.sum(ps[j:], axis=0) for j in range(n)]          # P_1..P_n ; last propagator has P=0
    out = np.zeros((4,)*n, complex)
    for js in itertools.product(range(order+1), repeat=n):
        if sum(js) != order: continue
        for mus in itertools.product(range(4), repeat=n):
            M = PM.const(g5.copy()); Nprop = 0
            for j in range(n):
                M = M.mulN(m); Nprop += 1                                    # S(k)
                for _ in range(js[j]):
                    M = M.mulconst(-1j*slash(Ps[j])).mulN(m); Nprop += 1     # (-i Pslash S(k))^j
                M = M.mulconst(gam[mus[j]]@PROJ[chis[j]])
            M = M.mulN(m); Nprop += 1
            out[mus] += 1j*m*(-1j)**n*integrate(M.trace(), Nprop, m, Lam)
    return out
ok = True
def rep(name, val, tol=1e-10):
    global ok; good = val < tol; ok &= bool(good); print(f"  [{'PASS' if good else 'FAIL'}] {name}: {val:.2e}")
d = np.eye(4)
p1, p2, p3 = rng.normal(size=4), rng.normal(size=4), rng.normal(size=4)

print("== n=1 (two-point Jacobian kernel, O(alpha A)); note eq. (kernels) line 1 and the display after 'Example, n=1'")
for m in (1.0, 2.7):
    K = kernel('R', [p1], 3, m); KL = kernel('L', [p1], 3, m)
    rep(f"m={m}: order p^3:  K^R_mu = (i/3) p^2 p_mu   (m-independent)", np.abs(K - 1j/3*(p1@p1)*p1).max())
    rep(f"m={m}:             K^L = -K^R", np.abs(K+KL).max())
    K5 = kernel('R', [p1], 5, m)
    rep(f"m={m}: order p^5:  -2i p_mu * (p^4/(60 m^2))  (note: +p^4/60m^2 inside the bracket)", np.abs(K5 - (-2j)*p1*(p1@p1)**2/(60*m*m)).max())
    for Lam in (1e3, 1e5):
        K1 = kernel('R', [p1], 1, m, Lam)
        pred = -2j*p1*m*m*(log(Lam**2/m**2) - 1)
        rep(f"m={m}, Lambda={Lam:g}: order p^1 (divergent): K^R_mu = -2i p_mu m^2 (ln(Lam^2/m^2) - 1) + O(m^4/Lam^2)", np.abs(K1-pred).max()/np.abs(pred).max(), tol=1e-4)
    rep(f"m={m}: order p^0 vanishes (cutoff 1e3)", np.abs(kernel('R', [p1], 0, m, 1e3)).max())
print("   -> the m^2 x log-divergent photon-mass-variation term is confirmed; coefficient of the log: -2i p_mu m^2 (universal),")
print("      the '-1' is specific to the sharp cutoff on the loop momentum with this routing.")

print("== n=2, sterile partner (RR): note eq. (kernels) line 2; 2004.14398 eq. (BIMSp1_BonDeGG)")
for m in (1.0, 2.7):
    K = kernel('RR', [p1, p2], 2, m)
    even = 1j/3*((p1@p1 - p2@p2)*d - 2*np.outer(p1, p1) + 2*np.outer(p2, p2))
    odd = -2j/3*np.einsum('mnrs,r,s->mn', eps, p1, p2)
    rep(f"m={m}: K^RR = (i/3)[(p1^2-p2^2) d - 2 p1p1 + 2 p2p2] - (2i/3) eps p1 p2", np.abs(K-even-odd).max())
    rep(f"m={m}: order p^0 of K^RR (would be m^2 log) vanishes", np.abs(kernel('RR', [p1, p2], 0, m, 1e3)).max())
    for chi, sgn in (('RL', +1), ('LR', -1)):
        K0 = kernel(chi, [p1, p2], 0, m, 1e4); L = log(1e8/m**2)
        c = (K0[0, 0]/(2j*m*m)).real
        rep(f"m={m}: K^{chi} order p^0 = {sgn:+d} 2i m^2 (ln(Lam^2/m^2) + c) delta_mu_nu, c = {sgn*c - L:+.4f}; off-diagonal/trace-free part", np.abs(K0 - K0[0, 0]*d).max())
        rep(f"       log coefficient equals that of n=1 (so the divergence is delta_alpha of -m^2 ln(Lam^2) tr(R-L)^2/16pi^2)", abs(sgn*c - L + 1), tol=1e-3)
print("   2004.14398 (BIMSp1_BonDeGG) divergent part: S2 f^abc[(p1^2-p2^2) g - 2 p1p1 + 2 p2p2] + 2 d_R^abc eps p1 p2:")
print("   same even tensor; |odd/even| = 2 in both; group structure follows from K_even antisymmetric / K_odd symmetric under (p1,mu)<->(p2,nu):")
K = kernel('RR', [p1, p2], 2, 1.0); Ksw = kernel('RR', [p2, p1], 2, 1.0).T
Ke = 1j/3*((p1@p1 - p2@p2)*d - 2*np.outer(p1, p1) + 2*np.outer(p2, p2))
rep("K_even(p1,mu;p2,nu) = -K_even(p2,nu;p1,mu)  -> multiplies tr(T^a[T^b,T^c]) = i S2 f^abc", np.abs((K+Ksw)/2 - (K-Ke)).max())
rep("K_odd symmetric -> multiplies tr(T^a{T^b,T^c})/2 = d_R^abc/2 ; ratio to n=1: (i/3)/(i/3) = 1 as in (BIMSp1_BonDeG):(BIMSp1_BonDeGG) = S2/3 : S2/3", 0.0)

print("== n=3 (four-point Jacobian kernel, O(alpha A^3)): note eq. (kernels) line 3")
for m in (1.0, 2.7):
    K = kernel('RRR', [p1, p2, p3], 1, m); q = p1+p2+p3
    even = 1j/3*(np.einsum('mn,r->mnr', d, q) - np.einsum('mr,n->mnr', d, q) + np.einsum('nr,m->mnr', d, q))
    odd = -1j/3*np.einsum('mnrs,s->mnr', eps, q)
    rep(f"m={m}: K^RRR = (i/3) q_s [d_mn d_rs - d_mr d_ns + d_ms d_nr] - (i/3) eps_mnrs q_s", np.abs(K-even-odd).max())
print("== n=4: K^RRRR at order p^0")
K4 = kernel('RRRR', [p1, p2, p3, rng.normal(size=4)], 0, 1.3)
rep("K^RRRR = 0", np.abs(K4).max())

print("== abelian position-space coefficients (sterile partner, R = eY A):")
print("   n=1:  Delta = Int alpha(-p) A_mu(p) (i/3) p^2 p_mu = -(1/3) Int alpha d^2 d.A = -delta_alpha[(1/6) Int A d^2 A]")
A = rng.normal(size=4); q = p1
full = np.einsum('mnr,m,n,r->', 1j/3*(np.einsum('mn,r->mnr', d, q) - np.einsum('mr,n->mnr', d, q) + np.einsum('nr,m->mnr', d, q)), A, A, A)
rep("   n=3 abelian contraction: K_mnr A_m A_n A_r = (i/3) (q.A) A^2  -> Delta = (1/3) Int alpha d.(A A^2) = -delta_alpha[-(1/12) Int (A^2)^2]", abs(full - 1j/3*(q@A)*(A@A)))
Kodd = -1j/3*np.einsum('mnrs,s,m,n,r->', eps, q, A, A, A)
rep("   abelian: eps part of n=3 drops", abs(Kodd))
print("   => C_E = (1/16pi^2) Int [ (1/6) A d^2 A - (1/12)(A^2)^2 ],  Minkowski S_fct = -C_E: -(1/6) A d^2 A + (1/12)(A^2)^2   (2109.11042 eq. (Sfct1L) gauge terms)")
print("   consistent anomaly, abelian: Delta_odd = (-2i/3) Int alpha eps d_mu A_nu d_rho A_sigma /16pi^2 = -(i/24pi^2) Int alpha eps dA dA = -(i/96 pi^2) alpha eps F F")
print("   covariant (per Weyl fermion): (1/32 pi^2) eps F F  ->  ratio 1/3")

def kernel_c(chis, ps, pols, order, m, Lam=None):
    """same as kernel(), but with the vertices contracted with polarisation vectors pols[j] (scalar result)"""
    n = len(chis); Ps = [np.sum(ps[j:], axis=0) for j in range(n)]; tot = 0j
    for js in itertools.product(range(order+1), repeat=n):
        if sum(js) != order: continue
        M = PM.const(g5.copy()); Nprop = 0
        for j in range(n):
            M = M.mulN(m); Nprop += 1
            for _ in range(js[j]):
                M = M.mulconst(-1j*slash(Ps[j])).mulN(m); Nprop += 1
            M = M.mulconst(slash(pols[j])@PROJ[chis[j]])
        M = M.mulN(m); Nprop += 1
        tot += 1j*m*(-1j)**n*integrate(M.trace(), Nprop, m, Lam)
    return tot
print("== abelian, partner with charge Y_L (R = Y_R A, L = Y_L A, alpha_A = (Y_R-Y_L) alpha): 2411.02543 eq. (Sfct_YLYR_1-Loop)")
print("   one abelian field: Bose symmetrisation = sum over the assignments of (momentum, amplitude) pairs to the slots")
B = [rng.normal(size=4) for _ in range(3)]; P = [p1, p2, p3]
chk = kernel_c('RRR', P, B, 1, 1.0) - np.einsum('mnr,m,n,r->', kernel('RRR', P, 1, 1.0), *B)
rep("contracted engine = uncontracted engine (RRR)", abs(chk))
S2 = {c: sum(kernel_c(c, [P[a] for a in pm], [B[a] for a in pm], 2, 1.0) for pm in itertools.permutations(range(2))) for c in ('RR', 'RL', 'LR', 'LL')}
S3 = {''.join(c): sum(kernel_c(''.join(c), [P[a] for a in pm], [B[a] for a in pm], 1, 1.0) for pm in itertools.permutations(range(3))) for c in itertools.product('RL', repeat=3)}
q = p1+p2+p3
sym3 = 2*((q@B[0])*(B[1]@B[2]) + (q@B[1])*(B[0]@B[2]) + (q@B[2])*(B[0]@B[1]))     # symmetrised (q.A) A^2
e2 = np.einsum('mnrs,m,n,r,s->', eps, B[0], B[1], p1, p2)
for YR, YL in ((1.0, 0.0), (1.0, 3.0), (0.7, -1.9), (2.0, 2.0)):
    Y = {'R': YR, 'L': YL}
    t2 = sum(Y[c[0]]*Y[c[1]]*S2[c] for c in S2)
    rep(f"(YR,YL)=({YR},{YL}): n=2 = (YR^2+YR YL+YL^2) x 2 x (-2i/3) eps(B1,B2,p1,p2), even part cancels  [x(YR-YL): anomaly ~ YR^3-YL^3]", abs(t2 - 2*(-2j/3)*(YR*YR+YR*YL+YL*YL)*e2))
    t3 = sum(Y[c[0]]*Y[c[1]]*Y[c[2]]*S3[c] for c in S3)
    rep(f"(YR,YL)=({YR},{YL}): n=3 = (YR-YL)^3 (i/3) sym[(q.A)A^2]  [x(YR-YL): quartic counterterm ~ (YR-YL)^4/12]", abs(t3 - (YR-YL)**3*1j/3*sym3))
print("   individual mixed-chirality n=3 kernels are NOT functions of q only; e.g. unsymmetrised RRL vs symmetrised:",
      f"{kernel_c('RRL', P, B, 1, 1.0):.4f}, {kernel_c('RRL', [P[1], P[0], P[2]], [B[1], B[0], B[2]], 1, 1.0):.4f}")
print("ALL PASS" if ok else "SOME FAILED")
