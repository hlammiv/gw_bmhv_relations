"""Track J3, 4D abelian, one Dirac field with charges yR (on P_R) and yL (on P_L).  Units 1/(16 pi^2).

Notation (see j3_2d.py and the note derivation/trackJ3/trackJ3_measure.tex):
  current kernels: j_mu(x) = (1/r!) int e^{i sum p x} K_{mu;nu_1..nu_r}(p_1..p_r) A_nu_1(p_1)..A_nu_r(p_r),
  K summed over leg orderings (Bose symmetric), W = -ln det, j = dW/dA.
  H_ch  : heavy loop, ordinary mass m=1 pairing R and L, vertices gamma Q, Q = yR P_R + yL P_L, current gamma Q
          (= the BMHV mode at |khat| = m, Track J eq. star / Clifford rotation).
  H_vec^{slot s}: sum over chi of a vector-like heavy Dirac fermion of charge y_chi with P_chi at vertex s.
  j*  = j_BMHV - j_F = [H_vec^{slot mu}]_{m^0} - [H_ch]_{m^0}             (mode formula, MODE)
  curvature kernel of j_F: C_{mu nu rho}(p,q) = K^F_{mu;nu rho}(p,q) - K^F_{nu;mu rho}(-p-q,q)
          = -[H_vec^{slot mu} - H_vec^{slot nu}]_{m^0}                    (common routing; massless parts identical)
  Bardeen-Zumino prediction (no BMHV input): j_cons = (1/3) sum_slots T^{slot}  =>
          j*_odd(BZ) = j_cons - T^{mu} = -(1/3)[(H^nu - H^mu) + (H^rho - H^mu)]_{m^0}.
"""
import itertools, sys, time
from j3lib import Engine, fr
from sympy import Symbol, symbols, simplify, Rational, I, expand, factor, Matrix, LeviCivita, Poly, collect

E = Engine(4)
yR, yL = E.yR, E.yL
Q = E.add(E.scal(yR, E.PR), E.scal(yL, E.PL))
one = E.one
ok_all = True
def report(name, good):
    global ok_all
    ok_all &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}", flush=True)

ps = symbols('p0:4'); qs = symbols('q0:4'); rs = symbols('r0:4')
yr, yl = symbols('yR yL')
d = lambda a, b: 1 if a == b else 0
eps = lambda *ix: LeviCivita(*ix)

def Hvec(mu, nus, moms, deg, slot):
    """sum over chiralities; slot = -1: projector at the current vertex, slot = j: at leg j"""
    tot = E.R(0)
    for y, P in ((yR, E.PR), (yL, E.PL)):
        yy = E.scal(y, one); yP = E.scal(y, P)
        Q0 = yP if slot == -1 else yy
        Qs = [yP if j == slot else yy for j in range(len(nus))]
        tot += E.kernel(Q0, Qs, mu, nus, moms, deg)
    return tot

def Hch(mu, nus, moms, deg):
    return E.kernel(Q, [Q] * len(nus), mu, nus, moms, deg)

t0 = time.time()
# ---------------------------------------------------------------- two-point, degree 2 (m^0)
print("== two-point: j*_mu = K_{mu nu}(p) A_nu(p)", flush=True)
K2 = {}
for mu in range(4):
    for nu in range(4):
        K2[mu, nu] = E.to_sympy(E.integrate(Hvec(mu, [nu], [0], 2, -1) - Hch(mu, [nu], [0], 2), 2))
p2 = sum(x ** 2 for x in ps)
# fit a p^2 delta + b p p
a, b = symbols('a b')
eqs = [expand(K2[mu, nu] - (a * p2 * d(mu, nu) + b * ps[mu] * ps[nu])) for mu in range(4) for nu in range(4)]
from sympy import solve
coeffs = []
for e_ in eqs:
    coeffs += Poly(e_, *ps).coeffs()
sol = solve(coeffs, [a, b], dict=True)
print("   fit:", sol, flush=True)
s2 = sol[0]
nontr = factor(s2[a] + s2[b])
print("   non-transverse part (a+b) p^2 delta:", nontr, "  transverse part -b (p^2 delta - p p), -b =", factor(-s2[b]))
report("2-pt: non-transverse part of j* = +(1/3)(yR-yL)^2 p^2 A_mu  <=>  j*_even = -delta C_E/delta A, C_E = (1/16pi^2)(1/6)(yR-yL)^2 int A d^2 A",
       simplify(nontr - Rational(1, 3) * (yr - yl) ** 2) == 0)
report("2-pt: no parity-odd part", all(simplify(K2[mu, nu] - K2[nu, mu]) == 0 for mu in range(4) for nu in range(4)))
print(f"   ({time.time()-t0:.0f}s)", flush=True)

# ---------------------------------------------------------------- three-point, degree 1
print("== three-point: j*_mu = (1/2) K_{mu nu rho}(p,q) A_nu(p) A_rho(q)", flush=True)
Kst, Cslot, BZ = {}, {}, {}
for mu, nu, rho in itertools.product(range(4), repeat=3):
    hmu = Hvec(mu, [nu, rho], [0, 1], 1, -1)
    hnu = Hvec(mu, [nu, rho], [0, 1], 1, 0)
    hrho = Hvec(mu, [nu, rho], [0, 1], 1, 1)
    hch = Hch(mu, [nu, rho], [0, 1], 1)
    Kst[mu, nu, rho] = E.to_sympy(E.integrate(hmu - hch, 1))
    Cslot[mu, nu, rho] = E.to_sympy(E.integrate(-(hmu - hnu), 1))
    # T^s - T^mu = -(H^s - H^mu);  j*_BZ = (1/3)[(T^nu-T^mu)+(T^rho-T^mu)] = -(1/3)[(H^nu-H^mu)+(H^rho-H^mu)]
    BZ[mu, nu, rho] = Rational(-1, 3) * E.to_sympy(E.integrate((hnu - hmu) + (hrho - hmu), 1))
print(f"   ({time.time()-t0:.0f}s)", flush=True)

def fit3(K, label):
    A_, B_ = symbols('A_ B_')
    cs = []
    for mu, nu, rho in itertools.product(range(4), repeat=3):
        model = sum(eps(mu, nu, rho, s) * (A_ * ps[s] + B_ * qs[s]) for s in range(4))
        cs += Poly(expand(K[mu, nu, rho] - model), *ps, *qs).coeffs()
    sol = solve(cs, [A_, B_], dict=True)
    if not sol:
        print(f"   {label}: not of the form eps(A p + B q)  -> residual structure present")
        return None
    print(f"   {label}: eps_(mu nu rho s) (A p + B q)_s with A = {factor(sol[0][A_])}, B = {factor(sol[0][B_])}")
    return factor(sol[0][A_]), factor(sol[0][B_])

fK = fit3(Kst, "j* (mode formula)")
fB = fit3(BZ, "j*_odd (Bardeen-Zumino, slot formula)")
fC = fit3(Cslot, "curvature kernel C of j_F")
report("3-pt: j* is purely parity odd, of the form a eps(p - q) (Bose symmetric), no parity-even cubic term", fK is not None and simplify(fK[0] + fK[1]) == 0)
report("3-pt: j* proportional to yR^3 - yL^3 (no yR^2 yL, yR yL^2 terms)", fK is not None and simplify(fK[0] / (yr ** 3 - yl ** 3)).free_symbols == set())
report("3-pt: j*(mode formula, BMHV chiral heavy mode) == j_cons - j_cov (Bardeen-Zumino, vector-PV slots only)",
       fK is not None and fB is not None and simplify(fK[0] - fB[0]) == 0 and simplify(fK[1] - fB[1]) == 0)
report("curvature kernel depends only on the momentum q of A (gauge invariant: ~ eps eta zeta F)", fC is not None and simplify(fC[0]) == 0)
report("curl(j*) = -curvature(j_F):  c2 = 3a", fK is not None and fC is not None and simplify(fC[1] - 3 * fK[0]) == 0)
aval = fK[0]
print(f"   a = {aval}   (expect |a| = 4/3 (yR^3-yL^3): P_BZ = (1/24 pi^2) eps A F per unit charge)")
report("|a| = (4/3)(yR^3 - yL^3)", simplify(aval ** 2 - Rational(16, 9) * (yr ** 3 - yl ** 3) ** 2) == 0)
print(f"   ({time.time()-t0:.0f}s)", flush=True)

# ---------------------------------------------------------------- four-point, degree 0
print("== four-point: j*_mu = (1/6) K_{mu nu rho sig} A A A, constant fields", flush=True)
comps = [(0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0), (0, 1, 2, 3), (0, 0, 0, 1), (1, 2, 1, 2), (3, 3, 2, 2)]
K4 = {}
for c in comps:
    mu, nu, rho, sg = c
    K4[c] = factor(E.to_sympy(E.integrate(Hvec(mu, [nu, rho, sg], [0, 1, 2], 0, -1) - Hch(mu, [nu, rho, sg], [0, 1, 2], 0), 0)))
    print("   K4", c, "=", K4[c], flush=True)
c1, c2, c3, c4 = K4[0, 0, 1, 1], K4[0, 1, 0, 1], K4[0, 1, 1, 0], K4[0, 1, 2, 3]
report("4-pt isotropic and fully symmetric: c1 = c2 = c3, c1+c2+c3 = K(0000), eps part = 0, K(0001) = 0",
       simplify(c1 - c2) == 0 and simplify(c2 - c3) == 0 and simplify(K4[0, 0, 0, 0] - 3 * c1) == 0 and c4 == 0 and K4[0, 0, 0, 1] == 0
       and simplify(K4[1, 2, 1, 2] - c2) == 0 and simplify(K4[3, 3, 2, 2] - c1) == 0)
print("   c1 =", c1, "  (expect (2/3)(yR-yL)^4 from C_E = -(1/16pi^2)(1/12)(yR-yL)^4 int (A^2)^2)")
report("4-pt: j*_even = -delta C_E/delta A with the (yR-yL)^4/12 coefficient", simplify(c1 - Rational(2, 3) * (yr - yl) ** 4) == 0)
print(f"   ({time.time()-t0:.0f}s)")
print("ALL PASS" if ok_all else "SOME FAILED")
