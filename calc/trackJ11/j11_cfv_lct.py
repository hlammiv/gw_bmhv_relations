"""Track J11 (4): internal, metric-free consistency of CFV 2205.10381 between the eps part of (anomalyFerm2)/(A21)
and the eps line of (LctA2).  No kernels, no Euclidean/Minkowski step: all objects carry lower indices and the
bare symbol eps^{mu nu a b}; only the algebra of CFV's own gauge transformation enters.

CFV: delta_alpha Gamma = int alpha_a L_a Gamma,  L_a Gamma (eps part) = -tr[T_A^a a2^eps],
     delta_alpha A^a = d alpha^a + f^{abc} alpha^b A^c  ->  matrix form delta X = d a_X - i[a_X, X]  (X = R, L; a_X = alpha^a T_X^a)
     The eps line of L_ct must satisfy  delta S_ct^eps + int(-tr[(a_R - a_L)/2 a2^eps]) = 0  whenever (georgi) holds.
Here: solve  delta(x C_raw) - P = y (BZ[R] - BZ[L])  for (x, y), where P = int tr[(a_R-a_L)/2 a2eps],
C_raw = int eps Tr{8/3 dV{V,A} + 4i VVVA + 4i/3 VAAA}  (LctA2 line 1 without 1/16pi^2) and BZ[X] is the
consistent-anomaly polynomial eps tr[a_X d_m(X_n d_r X_s + (i/2) X_n X_r X_s)] (Bardeen-Zumino form for
D = d + iX, delta X = d a - i[a,X]); BZ[R]-BZ[L] vanishes under (georgi) [its group factors are d^{abc}, D^{abcd}].
CFV as printed requires x = 1."""
import os, sys, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'trackJ'))
from jlib import FP, comm, ip, dirderiv, Cfg      # algebra utilities only (no kernels)   # noqa: E402
rng = np.random.default_rng(77)
ok_all = True
def report(name, err, scale, tol=1e-9):
    global ok_all
    good = abs(err) < tol*max(1.0, abs(scale)); ok_all &= good
    print(f"[{'PASS' if good else 'FAIL'}] {name}: |err|={abs(err):.2e} (scale {abs(scale):.2e})")
EPS = []
for p in itertools.permutations(range(4)):
    s = 1
    for i in range(4):
        for j in range(i+1, 4):
            if p[i] > p[j]: s = -s
    EPS.append((p, s))
def VA(f):
    V = [0.5*(r+l) for r, l in zip(f['R'], f['L'])]; Ax = [0.5*(r-l) for r, l in zip(f['R'], f['L'])]
    return V, Ax
def a2eps(f):
    V, Ax = VA(f)
    Vmn = {(m, n): V[n].D(m) - V[m].D(n) + 1j*comm(V[m], V[n]) + 1j*comm(Ax[m], Ax[n]) for m in range(4) for n in range(4) if m != n}
    Amn = {(m, n): Ax[n].D(m) - Ax[m].D(n) + 1j*comm(V[m], Ax[n]) + 1j*comm(Ax[m], V[n]) for m in range(4) for n in range(4) if m != n}
    tot = FP()
    for (m, n, a, b), e in EPS:
        tot = tot + e*(Vmn[(m, n)]*Vmn[(a, b)] + (1/3)*(Amn[(m, n)]*Amn[(a, b)])
                       - (8j/3)*(Ax[a]*Ax[b]*Vmn[(m, n)] + Ax[a]*Vmn[(m, n)]*Ax[b] + Vmn[(m, n)]*Ax[a]*Ax[b])
                       - (32/3)*(Ax[m]*Ax[n]*Ax[a]*Ax[b]))
    return tot
def C_raw(f):
    V, Ax = VA(f); tot = 0.0
    for (m, n, a, b), e in EPS:
        X = (8/3)*(V[n].D(m)*(V[a]*Ax[b] + Ax[b]*V[a])) + 4j*(V[m]*V[n]*V[a]*Ax[b]) + (4j/3)*(V[m]*Ax[n]*Ax[a]*Ax[b])
        tot += e*X.integ_tr()
    return tot
def BZ(a, X):
    tot = 0.0
    for (m, n, r, s), e in EPS:
        tot += e*ip(a, (X[n]*X[s].D(r) + 0.5j*(X[n]*X[r]*X[s])).D(m))
    return tot
def cfv_var(aR, aL, f):        # CFV: delta X = d a_X - i [a_X, X]
    return {c: [a.D(mu) - 1j*comm(a, X) for mu, X in enumerate(f[c])] for c, a in (('R', aR), ('L', aL))}

# sanity: BZ is WZ-consistent for CFV's transformation and a single chirality (so it is "the" consistent anomaly)
c = Cfg(rng, 4, 2, order=2); a1, a2_, X = c.par(), c.par(), c.vec()
def BZf(f_, a): return BZ(a, f_['R'])
f1 = {'R': X, 'L': [FP() for _ in X]}
var1 = {'R': [a1.D(mu) - 1j*comm(a1, Y) for mu, Y in enumerate(X)], 'L': [FP() for _ in X]}
var2 = {'R': [a2_.D(mu) - 1j*comm(a2_, Y) for mu, Y in enumerate(X)], 'L': [FP() for _ in X]}
lhs = dirderiv(lambda g: BZf(g, a2_), f1, var1, deg=3) - dirderiv(lambda g: BZf(g, a1), f1, var2, deg=3)
# [delta_1, delta_2] X = delta_{a3} X with a3 = i[a1,a2]  for delta X = da - i[a,X]
rhs = BZ(1j*comm(a1, a2_), X)
report("BZ form is WZ-consistent for delta X = d a - i[a, X]", lhs - rhs, rhs)

rows, rhs = [], []
for trial in range(5):
    c = Cfg(rng, 4, 3); aR, aL, R, L = c.par(), c.par(), c.vec(), c.vec(); f = {'R': R, 'L': L}
    P = ip(0.5*(aR - aL), a2eps(f))
    dC = dirderiv(C_raw, f, cfv_var(aR, aL, f), deg=4)
    rows.append([dC, -(BZ(aR, R) - BZ(aL, L))]); rhs.append(P)
M = np.array(rows); b = np.array(rhs)
sol, *_ = np.linalg.lstsq(M, b, rcond=None)
print("   solve delta(x C_raw) - y (BZ_R - BZ_L) = P :  x =", np.round(sol[0], 10), "  y =", np.round(sol[1], 10),
      "  residual", np.abs(M@sol - b).max())
report("fit closes (P is a coboundary plus the anomaly polynomial)", np.abs(M@sol - b).max(), np.abs(b).max())
print(f"   CFV (LctA2) as printed needs x = 1; found x = {sol[0].real:.6f}")
report("x = 1/2: the printed eps line of (LctA2) is twice what cancels CFV's own (A21) eps part", sol[0] - 0.5, 1)
res1 = np.abs(M@np.array([1.0, sol[1]]) - b).max()
print(f"   with x = 1 (as printed) the best residual is {res1:.3e} vs |P| ~ {np.abs(b).max():.3e}")
print("\nALL PASS" if ok_all else "\nSOME FAILED")
sys.exit(0 if ok_all else 1)
