"""Position-space tests of the m^0 Jacobian Delta[alpha;A] in 4D (units 1/16 pi^2).
All functionals are evaluated on random matrix-valued Fourier polynomials (N x N hermitian, generic
non-commuting), so identities are tested for an arbitrary representation; no closed form is compared
with itself: Delta comes from kernels_d4.json (Mathematica loop computation), the counterterm
functionals are typed in from the papers and varied numerically (exact polynomial derivative)."""
import numpy as np, itertools, sys
from jlib import *
rng = np.random.default_rng(20261117)
dim = 4; ker = load_kernels(4)
E4 = np.zeros((4,)*4)
for p in itertools.permutations(range(4)): E4[p] = np.linalg.det(np.eye(4)[list(p)])
EPS = [(idx, E4[idx]) for idx in itertools.product(range(4), repeat=4) if E4[idx] != 0]
ok_all = True
def report(name, val, scale, tol=1e-9):
    global ok_all
    good = abs(val) < tol*max(1.0, abs(scale)); ok_all &= good
    print(f"[{'PASS' if good else 'FAIL'}] {name}: |lhs|={abs(val):.3e}  (scale {abs(scale):.3e})")
def itr(x): return x.integ_tr()
def cfg(N, abelian=False, nm=2):
    c = Cfg(rng, 4, N, abelian=abelian); return c.par(), c.vec()
def cfg2(N):
    c = Cfg(rng, 4, N); return c

# ---------- local functionals of one matrix field A (R-only model) ----------
def O1(A): return sum(ip(A[m], A[m].D(n).D(n)) for m in range(4) for n in range(4))        # tr A d^2 A
def O2(A): dA = sum((A[m].D(m) for m in range(1, 4)), A[0].D(0)); return ip(dA, dA)           # tr (d.A)^2
def O3(A): return 1j*sum(ip(A[n].D(m), comm(A[m], A[n])) for m in range(4) for n in range(4))  # i tr dmAn [Am,An]
def O4(A): A2 = sum((A[m]*A[m] for m in range(1, 4)), A[0]*A[0]); return ip(A2, A2)
def O5(A): return sum(ip(A[m]*A[n], A[m]*A[n]) for m in range(4) for n in range(4))
OPS = [O1, O2, O3, O4, O5]
# prediction from 2004.14398 eq.(FiniteCT1Loop) gauge part, translated (see note): C_E mod tr F^2
A_PRED = np.array([1/6, 0, -2/3, -1/2, 5/12]); F2 = np.array([-2, -2, 4, 2, -2])
def Cfun(coef): return lambda f: sum(c*O(f['R']) for c, O in zip(coef, OPS))
def Dl(alpha, f, **kw): return Delta(ker, 4, alpha, f, **kw)
def Deven(alpha, f): return 0.5*(Dl(alpha, f) + Dl(alpha.reflect(0), refl_fields(f)))
def Dodd(alpha, f): return 0.5*(Dl(alpha, f) - Dl(alpha.reflect(0), refl_fields(f)))
def dC(C, alpha, f, alphaL=None):
    al = alphaL if alphaL is not None else FP()
    return dirderiv(C, f, gauge_var(alpha, al, f))

print("== A. R-only model, parity-even part: is Delta_even = -delta_alpha C with C from 2004.14398 (FiniteCT1Loop)?")
N = 3
for trial in range(3):
    alpha, A = cfg(N); f = {'R': A}
    de = Deven(alpha, f)
    report(f"A1 trial {trial}: Delta_even + delta C_pred", de + dC(Cfun(A_PRED), alpha, f), de)
# gauge invariance of tr F^2 in this machinery (sanity of the null vector)
alpha, A = cfg(N); f = {'R': A}
report("A2 delta(tr F^2 combination) = 0", dC(Cfun(F2), alpha, f), dC(Cfun([1, 0, 0, 0, 0]), alpha, f))
# independent fit: solve sum a_i delta O_i = -Delta_even on 12 random configurations
rows, rhs = [], []
for trial in range(12):
    alpha, A = cfg(N); f = {'R': A}
    rows.append([dC(Cfun(np.eye(5)[i]), alpha, f) for i in range(5)]); rhs.append(-Deven(alpha, f))
M = np.array(rows); b = np.array(rhs)
sv = np.linalg.svd(M, compute_uv=False)
a, *_ = np.linalg.lstsq(M, b, rcond=None)
lam = (a[1]-A_PRED[1])/F2[1]            # fix the invariant direction by the (d.A)^2 coefficient
print("   singular values of the fit matrix:", np.round(sv, 6), "(one null direction expected: tr F^2)")
print("   fitted (a1..a5) with a2 := 0 :", np.round((a - lam*F2).real, 8), " imag max", np.abs(a.imag).max())
print("   predicted                   :", A_PRED, "  fit residual", np.abs(M@a-b).max())
report("A3 fitted coefficients = prediction (mod tr F^2)", np.abs(a-lam*F2-A_PRED).max(), 1, tol=1e-8)
# abelian anchors (2109.11042 eq. Sfct1L): -1/6 A d^2 A (Minkowski) <-> +1/6 Euclid ; (A^2)^2: +1/12 (M) <-> -1/12 (E)
alpha, A = cfg(1, abelian=True); f = {'R': A}
Cab = lambda f: (1/6)*O1(f['R']) - (1/12)*O4(f['R'])
report("A4 abelian: Delta_even + delta[(1/6) A d^2 A - (1/12)(A^2)^2]", Deven(alpha, f) + dC(Cab, alpha, f), Deven(alpha, f))
print("   abelian n=1 and n=3 pieces separately:",
      "n=1:", Dl(alpha, f, only=1), " n=3:", Dl(alpha, f, only=3), " n=2:", Dl(alpha, f, only=2), "n=4:", Dl(alpha, f, only=4))

print("== B. parity-odd part: consistent anomaly?")
def Q1(alpha, A): return sum(e*ip(alpha, A[n].D(m)*A[s].D(r)) for (m, n, r, s), e in EPS)
def Q2(alpha, A, which):
    tot = 0
    for (m, n, r, s), e in EPS:
        X = [A[n], A[r], A[s]]; X[which] = X[which].D(m)
        tot += e*ip(alpha, X[0]*X[1]*X[2])
    return tot
rows, rhs = [], []
for trial in range(8):
    alpha, A = cfg(N); f = {'R': A}
    rows.append([Q1(alpha, A)] + [Q2(alpha, A, w) for w in range(3)]); rhs.append(Dodd(alpha, f))
M = np.array(rows); b = np.array(rhs); c, *_ = np.linalg.lstsq(M, b, rcond=None)
print("   Delta_odd = c1 eps tr[a dA dA] + sum_w c2w eps tr[a (A A A with d on slot w)]")
print("   c1 =", np.round(c[0], 8), " c2w =", np.round(c[1:], 8), " residual", np.abs(M@c-b).max())
report("B1 fit residual", np.abs(M@c-b).max(), np.abs(b).max())
report("B2 c1 = -2i/3  (i.e. |c1| = 1/(24 pi^2) in absolute units)", c[0] + 2j/3, 1)
report("B3 cubic term = (i/2) c1 x d(AAA): c2w/c1 = i/2 for all w", np.abs(c[1:]/c[0] - 0.5j).max(), 1)
# covariant normalisation from the same engine: vector background R=L=V, axial rotation alpha_A
alpha, V = cfg(N); f = {'R': V, 'L': V}
dv = Dodd(alpha, f); q = Q1(alpha, V)
alpha1, V1 = cfg(1, abelian=True); q1 = Q1(alpha1, V1); dv1 = Dodd(alpha1, {'R': V1, 'L': V1})
print("   vector-like check (known number): Delta_odd[alpha_A; V] / (eps tr[alpha_A dV dV]) abelian =", dv1/q1,
      "  [alpha_A = 2 alpha: -2i alpha (1/32pi^2) eps F F, the Fujikawa Jacobian]")
report("B4 abelian vector-like coefficient = -2i (covariant ABJ: (1/8pi^2) eps dV dV per unit alpha_A)", dv1/q1 + 2j, 1)
report("B5 ratio consistent/covariant = 1/3", c[0]/(dv1/q1) - 1/3, 1)
report("B6 vector-like parity-even part vanishes (R=L=V)", Deven(alpha, f), abs(dv))

print("== C. Wess-Zumino consistency: delta_a Delta[b] - delta_b Delta[a] = Delta[-i[a,b]]")
for trial in range(2):
    c_ = cfg2(N); a_, b_, A = c_.par(), c_.par(), c_.vec(); f = {'R': A}
    lhs = Dl(b_, f, dfields=gauge_var(a_, FP(), f)) - Dl(a_, f, dfields=gauge_var(b_, FP(), f))
    rhs_ = Dl((-1j)*comm(a_, b_), f)
    report(f"C1 R-only (even+odd) trial {trial}", lhs - rhs_, rhs_)
# general (R,L) model: parameters (aR,aL), Delta depends on aR-aL only
for trial in range(2):
    c_ = cfg2(2); aR, aL, bR, bL, R, L = c_.par(), c_.par(), c_.par(), c_.par(), c_.vec(), c_.vec(); f = {'R': R, 'L': L}
    lhs = Dl(bR-bL, f, dfields=gauge_var(aR, aL, f)) - Dl(aR-aL, f, dfields=gauge_var(bR, bL, f))
    rhs_ = Dl((-1j)*(comm(aR, bR) - comm(aL, bL)), f)
    report(f"C2 general (R,L) trial {trial}", lhs - rhs_, rhs_)
# vector covariance: beta_R=beta_L=beta
c_ = cfg2(2); aA, be, R, L = c_.par(), c_.par(), c_.vec(), c_.vec(); f = {'R': R, 'L': L}
lhs = Dl(aA, f, dfields=gauge_var(be, be, f)); rhs_ = Dl((-1j)*comm(be, aA), f)
report("C3 vector covariance: delta^V_beta Delta[a_A] = Delta[-i[beta,a_A]]", lhs - rhs_, rhs_)
# constant alpha (global R rotation) in the R-only model
al0 = FP({(0, 0, 0, 0): (lambda m: m+m.conj().T)(rng.normal(size=(N, N))+1j*rng.normal(size=(N, N)))})
c_ = cfg2(N); A = c_.vec(); report("C4 Delta[constant alpha] = 0 (R-only)", Dl(al0, {'R': A}), Dl(c_.par(), {'R': A}))

print("== D. abelian, partner of charge Y_L: dependence on charges (Ebert et al. eq. Sfct_YLYR_1-Loop)")
alpha, A = cfg(1, abelian=True)
def scal(c, X): return [c*x for x in X]
tab = []
for YR, YL in [(1, 0), (2, 0), (1, 1), (1, -1), (2, 1), (3, -2), (0.7, 1.9)]:
    f = {'R': scal(YR, A), 'L': scal(YL, A)}; aA = (YR-YL)*alpha
    e1 = 0.5*(Dl(aA, f, only=1)+Dl(aA.reflect(0), refl_fields(f), only=1))
    e3 = 0.5*(Dl(aA, f, only=3)+Dl(aA.reflect(0), refl_fields(f), only=3))
    od = Dodd(aA, f); e2 = 0.5*(Dl(aA, f, only=2)+Dl(aA.reflect(0), refl_fields(f), only=2))
    tab.append((YR, YL, e1, e3, od, e2))
r0 = tab[0]
for YR, YL, e1, e3, od, e2 in tab:
    report(f"D ({YR},{YL}) even 2pt ~ (YR-YL)^2", e1 - r0[2]*(YR-YL)**2, r0[2])
    report(f"D ({YR},{YL}) even 4pt ~ (YR-YL)^4", e3 - r0[3]*(YR-YL)**4, r0[3])
    report(f"D ({YR},{YL}) odd ~ YR^3-YL^3", od - r0[4]*(YR**3-YL**3), r0[4])
    report(f"D ({YR},{YL}) even 3pt = 0", e2, r0[2])

print("== E. general (R,L): parity-even part vs counterterm of 2205.10381 eq.(LctA2), non-epsilon terms")
def Cornella(f):
    R, L = f['R'], f['L']
    V = [0.5*(r+l) for r, l in zip(R, L)]; Ax = [0.5*(r-l) for r, l in zip(R, L)]
    DA = [[Ax[n].D(m) + 1j*comm(V[m], Ax[n]) for n in range(4)] for m in range(4)]   # D^V_m A_n
    tot = 0
    divA = sum((DA[m][m] for m in range(1, 4)), DA[0][0])
    tot += 2*ip(divA, divA)
    for m in range(4):
        for n in range(4):
            tot += -(4/3)*ip(DA[m][n], DA[m][n])
            c = comm(Ax[m], Ax[n]); tot += -(4/3)*ip(c, c)
            tot += (4/3)*ip(Ax[m]*Ax[n], Ax[m]*Ax[n])
            Amn = DA[m][n] - DA[n][m]; tot += ip(Amn, Amn)
    return -tot       # Euclidean counterterm = -(Minkowski Lagrangian with Euclidean contractions)
for trial in range(2):
    c_ = cfg2(2); aR, aL, R, L = c_.par(), c_.par(), c_.vec(), c_.vec(); f = {'R': R, 'L': L}
    de = Deven(aR-aL, f); dc = dirderiv(Cornella, f, gauge_var(aR, aL, f))
    print("   Delta_even =", de, "  delta C =", dc)
    report(f"E trial {trial}: Delta_even + delta C_Cornella", de + dc, de)
print("ALL PASS" if ok_all else "SOME FAILED")
