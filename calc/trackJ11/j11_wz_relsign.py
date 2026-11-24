"""Track J11 (2/3): the relative sign between the d_R^{abc} (cubic in g) and D_R^{abcd} (quartic in g) terms of the
consistent anomaly, decided by Wess-Zumino consistency.  Metric free: all fields carry lower indices and the
functionals use the bare symbol eps^{mu nu rho sigma}; no Euclidean/Minkowski input.  Own minimal Fourier-polynomial
engine (independent of calc/trackJ/jlib.py).

Conventions tested (typed in from the TeX):
  BM 2004.14398:  D = d - i g G^a T^a,  s G^a = d c^a + g f^{abc} G^b c^c   ->  delta G = dc + i g [c, G]   (kappa=+1)
  BS 2303.09120 (YM section): D = d + i g G^a T^a, s G^a = d c^a + g f^{abc} c^b G^c -> delta G = dc - i g [c, G] (kappa=-1)
Functionals (matrix form, c = c^a T^a, G = G^a T^a):
  F_d[c] = eps^{mu nu rho sigma} int tr( c {d_rho G_mu, d_sigma G_nu} )      = int d^{abc} c_a eps (d_rho G^b_mu)(d_sigma G^c_nu)
  F_D[c] = -6 i eps^{mu nu rho sigma} int tr( c d_sigma(G_mu G_nu G_rho) ) = int D^{abcd} c_a eps d_sigma(G^b_mu G^c_nu G^d_rho)
(the two group-theory identities are checked in part A with su(3) generators).
WZ: delta_{c1} A[c2] - delta_{c2} A[c1] = A[c3],  c3 = -i kappa g [c1, c2].
"""
import itertools, sys
import numpy as np
rng = np.random.default_rng(20261119)
ok_all = True
def check(name, err, scale=1.0, tol=1e-9):
    global ok_all
    good = abs(err) < tol*max(1.0, abs(scale)); ok_all &= good
    print(f"[{'PASS' if good else 'FAIL'}] {name}: |err| = {abs(err):.2e} (scale {abs(scale):.2e})")

def psign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i+1, len(p)):
            if p[i] > p[j]: s = -s
    return s
EPS = [(p, psign(p)) for p in itertools.permutations(range(4))]

# ---------------------------------------------------------------- A. group theory, su(3) fundamental
lam = np.zeros((8, 3, 3), complex)
lam[0][0, 1] = lam[0][1, 0] = 1
lam[1][0, 1] = -1j; lam[1][1, 0] = 1j
lam[2][0, 0] = 1; lam[2][1, 1] = -1
lam[3][0, 2] = lam[3][2, 0] = 1
lam[4][0, 2] = -1j; lam[4][2, 0] = 1j
lam[5][1, 2] = lam[5][2, 1] = 1
lam[6][1, 2] = -1j; lam[6][2, 1] = 1j
lam[7] = np.diag([1, 1, -2])/np.sqrt(3)
T = lam/2
tr = lambda *ms: np.trace(np.linalg.multi_dot(ms)) if len(ms) > 1 else np.trace(ms[0])
f = np.zeros((8, 8, 8)); d = np.zeros((8, 8, 8))
for a, b, c in itertools.product(range(8), repeat=3):
    f[a, b, c] = (-2j*tr(T[a]@T[b] - T[b]@T[a], T[c])).real          # [T^a,T^b] = i f^{abc} T^c, tr T^aT^b = delta/2
    d[a, b, c] = tr(T[a], T[b]@T[c] + T[c]@T[b]).real                 # BM: d^{abc} = Tr[T^a {T^b,T^c}]
check("A0 [T^a,T^b] = i f^{abc} T^c", max(np.abs(T[a]@T[b]-T[b]@T[a]-1j*np.einsum('c,cij->ij', f[a, b], T)).max()
                                          for a in range(8) for b in range(8)))
Dbm = np.zeros((8, 8, 8, 8), complex)
for a, b, c, e in itertools.product(range(8), repeat=4):
    perms = [((b, c, e), 1), ((c, e, b), 1), ((e, b, c), 1), ((c, b, e), -1), ((b, e, c), -1), ((e, c, b), -1)]
    s = sum(sg*tr(T[a], T[x]@T[y]@T[z]) for (x, y, z), sg in perms)/6
    Dbm[a, b, c, e] = -1j*6*s                                          # BM: D = (-i) 3! Tr[T^a T^[b T^c T^d]]
Dfd = 0.5*(np.einsum('abe,ecd->abcd', d, f) + np.einsum('ace,edb->abcd', d, f) + np.einsum('ade,ebc->abcd', d, f))
check("A1 BM: (-i)3! Tr[T^a T^[b T^c T^d]] = 1/2 (d^abe f^ecd + d^ace f^edb + d^ade f^ebc)", np.abs(Dbm - Dfd).max(), np.abs(Dbm).max())
check("A1' imaginary part of D vanishes (D real)", np.abs(Dbm.imag).max())
print("   => BS review eq.(DabcdRelation) without the 1/2 is D' = 2 D_BM; so D'/12 = D_BM/6.")
# pointwise matrix forms
cA = rng.normal(size=8); G = rng.normal(size=(4, 8)); w = rng.normal(size=4)
Gm = [np.einsum('a,aij->ij', G[m], T) for m in range(4)]; cm = np.einsum('a,aij->ij', cA, T)
lhs = sum(sg*np.einsum('abcd,a,b,c,d->', Dbm, cA, G[p[0]], G[p[1]], G[p[2]])*w[p[3]] for p, sg in EPS)
rhs = -6j*sum(sg*tr(cm, Gm[p[0]]@Gm[p[1]]@Gm[p[2]])*w[p[3]] for p, sg in EPS)
check("A2 D^{abcd} c_a eps G^b G^c G^d w = -6i eps tr(c G G G) w", lhs - rhs, abs(lhs))
# d-term: d^{abc} c_a X^b Y^c = tr(c {X, Y}) for any X^b, Y^c
X = rng.normal(size=8); Y = rng.normal(size=8)
Xm = np.einsum('a,aij->ij', X, T); Ym = np.einsum('a,aij->ij', Y, T)
check("A3 d^{abc} c_a X_b Y_c = tr(c {X,Y})", np.einsum('abc,a,b,c->', d, cA, X, Y) - tr(cm, Xm@Ym + Ym@Xm))

# ---------------------------------------------------------------- B. Fourier polynomials
class FP:
    def __init__(s, dd=None): s.d = dict(dd) if dd else {}
    def __add__(s, o):
        r = dict(s.d)
        for k, v in o.d.items(): r[k] = r.get(k, 0) + v
        return FP(r)
    def __rmul__(s, c): return FP({k: c*v for k, v in s.d.items()})
    def __sub__(s, o): return s + (-1)*o
    def __mul__(s, o):
        r = {}
        for k1, v1 in s.d.items():
            for k2, v2 in o.d.items():
                k = tuple(a+b for a, b in zip(k1, k2)); r[k] = r.get(k, 0) + v1@v2
        return FP(r)
    def D(s, m): return FP({k: 1j*k[m]*v for k, v in s.d.items()})
    def itr(s):
        v = s.d.get((0, 0, 0, 0)); return np.trace(v) if v is not None else 0.0
def com(a, b): return a*b - b*a
N = 3
def rmat(): return rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))     # generic complex: identity is algebraic
def config():
    while True:
        k1, k2 = rng.integers(-2, 3, size=(2, 4))
        if np.linalg.matrix_rank(np.array([k1, k2])) == 2: break
    Gf = [FP({tuple(int(x) for x in k1): rmat(), tuple(int(x) for x in -k1): rmat(),
              tuple(int(x) for x in k2): rmat(), tuple(int(x) for x in -k2): rmat()}) for _ in range(4)]
    def par():
        dd = {}
        for a in range(-2, 3):
            for b in range(-2, 3):
                if abs(a)+abs(b) <= 2: dd[tuple(int(x) for x in a*k1+b*k2)] = rmat()
        return FP(dd)
    return Gf, par
def ip(c, X):
    """int tr(c X) = sum_k tr(c[-k] X[k])"""
    tot = 0.0
    for k, v in X.d.items():
        w = c.d.get(tuple(-x for x in k))
        if w is not None: tot += np.einsum('ab,ba->', w, v)
    return tot
def F_d_ml(c, X, Y):       # multilinear form, F_d[c;G] = F_d_ml(c, G, G)
    tot = 0.0
    for p, sg in EPS:
        a, b = X[p[0]].D(p[2]), Y[p[1]].D(p[3])
        tot += sg*ip(c, a*b + b*a)
    return tot
def F_D_ml(c, X, Y, Z):
    XY = {(m, n): X[m]*Y[n] for m in range(4) for n in range(4) if m != n}
    tot = 0.0
    for p, sg in EPS:
        tot += sg*ip(c, (XY[(p[0], p[1])]*Z[p[2]]).D(p[3]))
    return -6j*tot
def F_d(c, G): return F_d_ml(c, G, G)
def F_D(c, G): return F_D_ml(c, G, G, G)
def dF_d(c, G, dG): return F_d_ml(c, dG, G) + F_d_ml(c, G, dG)
def dF_D(c, G, dG): return F_D_ml(c, dG, G, G) + F_D_ml(c, G, dG, G) + F_D_ml(c, G, G, dG)
def var(c, G, kappa, g): return [c.D(m) + (1j*kappa*g)*com(c, G[m]) for m in range(4)]
def wz_residual(F, dF, c1, c2, G, kappa, g):
    lhs = dF(c2, G, var(c1, G, kappa, g)) - dF(c1, G, var(c2, G, kappa, g))
    c3 = (-1j*kappa*g)*com(c1, c2)
    return lhs - F(c3, G)

print("\n== B. WZ consistency of a F_d + b F_D: solve for b/a (g = 0.7)")
g = 0.7
for kappa, name in [(+1, "BM 2004.14398 (D = d - igG)"), (-1, "BS 2303.09120 (D = d + igG)")]:
    rows = []
    for trial in range(4):
        Gf, par = config(); c1, c2 = par(), par()
        rows.append([wz_residual(F_d, dF_d, c1, c2, Gf, kappa, g), wz_residual(F_D, dF_D, c1, c2, Gf, kappa, g)])
    M = np.array(rows)
    r = -M[:, 0]/M[:, 1]
    print(f"   {name}: b/a from 4 configs = {np.round(r, 10)} ;  kappa g/6 = {kappa*g/6:.10f}")
    check(f"B {name}: WZ fixes b/a = kappa g/6", np.abs(r - kappa*g/6).max())
    check(f"B {name}: the opposite relative sign violates WZ", 0.0 if np.abs(M@np.array([1, -kappa*g/6])).max() > 1e-3*np.abs(M).max() else 1.0)

print("\n== C. the printed expressions (common prefactor -hbar g^2/16pi^2 dropped)")
# BM eq.(Anomalies) / (BIMSp1_BonDeGG)+(BonDeGGG):  ( S2/3 d g eps c dG dG  +  D/(3*3!) g^2 c eps d(GGG) )  [S2 = 1 in components]
# BS review l.8862-8864:                            ( -S2/3 d g eps c dG dG  +  D/(3*3!) g^2 c eps d(GGG) )
# Q_BM = eps^{mu nu rho sigma} (d_rho G_mu)(d_sigma G_nu) = F_d-density ;  C_BM = eps d_sigma(G_mu G_nu G_rho) = F_D-density
for name, a, b, kappa in [("BM components / Anomalies (S2->1)", g/3, g**2/18, +1),
                          ("BS review printed (S2->1)", -g/3, g**2/18, -1),
                          ("BM printed in BS convention (wrong)", g/3, g**2/18, -1)]:
    print(f"   {name}: b/a = {b/a:+.6f}; WZ requires {kappa*g/6:+.6f} in its own convention ->",
          "consistent" if abs(b/a - kappa*g/6) < 1e-12 else "INCONSISTENT")
check("C BM relative sign WZ-consistent with BM convention", (g**2/18)/(g/3) - g/6)
check("C BS relative sign WZ-consistent with BS convention", (g**2/18)/(-g/3) + g/6)
# general form ABJexplicit of the review: eps_{mu nu rho sigma} c_a d^mu( -g d ^{abc} d^nu G_b^rho G_c^sigma + g^2 D'/12 G G G )
#  -> c ( -g d X + g^2 (2 D_BM)/12 Y ),  X = eps^{abcd} d_a G_b d_c G_d = -Q_BM,  Y = eps d_a(G_b G_c G_d) = -C_BM
#  -> c ( +g d Q_BM - g^2 D_BM/6 C_BM ):  b/a = -g/6 : consistent with kappa = -1 (review convention)
check("C BS eq.(ABJexplicit) (with D' = 2 D_BM) has b/a = -g/6, consistent with its D = d + igG", (-g**2/6)/g + g/6)
# sign bookkeeping used above: eps^{mu nu rho sigma} d_rho G_mu d_sigma G_nu vs eps^{abcd} d_a G_b d_c G_d
check("C' eps^{mu nu rho sigma} with (rho,mu,sigma,nu) -> (a,b,c,d) has sign -1  (Q_BM = -X)", psign((1, 3, 0, 2)) + 1)
check("C' eps^{mu nu rho sigma} d_sigma(...) -> eps^{sigma mu nu rho}: sign -1  (C_BM = -Y)", psign((1, 2, 3, 0)) + 1)

print("\nALL PASS" if ok_all else "\nSOME FAILED")
sys.exit(0 if ok_all else 1)
