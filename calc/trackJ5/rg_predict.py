"""
Track J5, part 1: RG bookkeeping for the three-loop beta function of the gauge coupling in BMHV with
minimal finite counterterms, from the two-loop conversion data already in the repo.  No loop integrals.

Conversion (fixed xi, exponential form; trackL_twoloop_conv.tex Sec. 6):
    Gamma_B[phi; a, xi] = Gamma_N[phi'; a_N, xi_N],  a_N = a e^{2 z_g(a,xi)},  xi_N = xi e^{z_xi(a,xi)}.
NDR (MS-bar, anticommuting gamma5): beta_N(a) = -2 a^2 (b0 + b1 a + b2 a^2 + b3 a^3), xi independent;
beta_xi^N = -2 gamma_N(a, xi) xi (Z_xi = Z_G).  The BMHV RG functions (beta_B, beta_xi^B) are the ones for
which the renormalized BMHV Green functions obey the RG equation; they follow from the two relations
    beta_N(a_N)            = d_a a_N beta_B + d_xi a_N beta_xi^B
    beta_xi^N(a_N, xi_N)   = d_a xi_N beta_B + d_xi xi_N beta_xi^B
solved order by order (nothing assumed about the form of beta_xi^B).
Run: python3 -I rg_predict.py
"""
import sympy as sp

a, xi, eps = sp.symbols('a xi epsilon')
R = sp.Rational
b0, b1, b2, b3 = sp.symbols('b0 b1 b2N b3N')
c1 = sp.Symbol('c1')
c2, c3 = sp.Function('c2')(xi), sp.Function('c3')(xi)
d1, d2, d3 = sp.Function('d1')(xi), sp.Function('d2')(xi), sp.Function('d3')(xi)
g1, g2, g3 = sp.Function('g1')(xi), sp.Function('g2')(xi), sp.Function('g3')(xi)
NMAX = 6     # keep a^5 in beta (four loops)


def ser(x, n=NMAX):
    return sp.expand(sp.series(sp.expand(x), a, 0, n).removeO())


def solve_B(zg, zxi, gamN):
    """return beta_B / (-2a^2) coefficients [bB0..bB3] and beta_xi^B, for given z_g, z_xi, gamma_N(a,xi)."""
    bB = sp.symbols('bB0:4')
    gB = sp.symbols('gB1:5')
    betaB = -2 * a**2 * sum(bB[i] * a**i for i in range(4))
    bxiB = -2 * xi * sum(gB[i] * a**(i + 1) for i in range(4))
    aN = ser(a * sp.exp(2 * zg))
    xN = ser(xi * sp.exp(zxi))
    betaN = ser(-2 * aN**2 * (b0 + b1 * aN + b2 * aN**2 + b3 * aN**3))
    bxiN = ser(-2 * xN * gamN(aN, xN))
    e1 = ser(sp.diff(aN, a) * betaB + sp.diff(aN, xi) * bxiB - betaN)
    e2 = ser(sp.diff(xN, a) * betaB + sp.diff(xN, xi) * bxiB - bxiN)
    sol = {}
    for n in range(2, NMAX):
        eqs = [sp.expand(e1.coeff(a, n).subs(sol)), sp.expand(e2.coeff(a, n - 1).subs(sol))]
        unk = [bB[n - 2], gB[n - 2]]
        s = sp.solve(eqs, unk, dict=True)
        assert len(s) == 1, (n, eqs)
        sol.update({k: sp.expand(v) for k, v in s[0].items()})
    return [sp.expand(sol[bB[i]]) for i in range(4)], [sp.expand(sol[gB[i]]) for i in range(4)]


# ---------------------------------------------------------------- 1. general two-coupling formula
gam_gen = lambda A_, X_: g1.subs(xi, X_) * A_ + g2.subs(xi, X_) * A_**2 + g3.subs(xi, X_) * A_**3
bB, gB = solve_B(c1 * a + c2 * a**2 + c3 * a**3, d1 * a + d2 * a**2 + d3 * a**3, gam_gen)
print("==== 1. general (non-abelian) case, c1 and d1 xi-independent constants assumed only where stated")
gen = {d1: sp.Symbol('d1c')}
print("b0_B - b0 =", sp.simplify(bB[0] - b0), ";  b1_B - b1 =", sp.simplify((bB[1] - b1)))
b2diff = sp.expand(bB[2] - b2)
print("b2_B - b2_N =", b2diff)
print("   (trackL3/zconv.out: 2*b0*c1**2 - 2*b0*c2(xi) + 2*b1*c1 - 2*gG1*xi*Derivative(c2(xi), xi))")
ref = 2 * b0 * c1**2 - 2 * b0 * c2 + 2 * b1 * c1 - 2 * g1 * xi * sp.diff(c2, xi)
assert sp.expand(b2diff - ref) == 0
print("   agrees with trackL3 (gG1 = g1).")
print("   z_xi enters b2_B only through ... nothing:", not b2diff.has(sp.Symbol('d1c')) and not any(
    b2diff.has(f) for f in (d1, d2, d3)))

# rewrite with c2 = A + B xi + C2q xi^2 (two-loop conversion constants are polynomials in xi)
A_, B_, Cq = sp.symbols('A B Cq')
lin = {c2: A_ + B_ * xi + Cq * xi**2}
b2poly = sp.expand(ref.subs(sp.Derivative(c2, xi), B_ + 2 * Cq * xi).subs(lin))
print("   with c2 = A + B xi + Cq xi^2:  b2_B - b2_N =", sp.collect(b2poly, xi))
print("   xi-dependent part = -2 xi (b0 + g1) (B + Cq xi) - 2 Cq xi^2 g1 ... :",
      sp.factor(sp.expand(b2poly - b2poly.subs(xi, 0))))

# ---------------------------------------------------------------- 2. abelian: a*xi is RG invariant
print("\n==== 2. abelian chiral QED (Ward identity: z_g = -z_A/2, z_xi = z_A; gamma_N = -(beta_N/a)/2... )")
# abelian NDR: e0 A0 = e A and xi0 = Z_A xi  ->  a xi RG invariant in 4D:  beta_xi/xi = -beta_a/a
gam_ab = lambda A_, X_: -(b0 * A_ + b1 * A_**2 + b2 * A_**3 + b3 * A_**4)
zA2, zA3 = sp.Function('zA2')(xi), sp.Function('zA3')(xi)
zA = zA2 * a**2 + zA3 * a**3            # Paper I photon convention: no one-loop photon conversion (c1 = 0)
bBa, gBa = solve_B(-zA / 2, zA, gam_ab)
for i, nm in enumerate(["b0", "b1", "b2", "b3"]):
    print("  %s_B - %s_N =" % (nm, nm), sp.expand(bBa[i] - [b0, b1, b2, b3][i]))
print("  beta_xi^B/xi = -beta_B/a exactly?",
      all(sp.expand(gBa[i] + bBa[i]) == 0 for i in range(4)))
b2ab = sp.expand(bBa[2] - b2)
assert sp.expand(b2ab - b0 * (zA2 - xi * sp.diff(zA2, xi))) == 0
print("  => b2_B - b2_N = b0 (zA2 - xi zA2')  : for zA2 linear in xi this is b0 zA2(0), xi INDEPENDENT.")
# numbers
T2, T4, T6 = sp.symbols('T2 T4 T6')
B0, B1, B2N = -R(2, 3) * T2, -2 * T4, T6 + R(11, 9) * T4 * T2
conv = {"Paper I/II (KS-type, E5)": (199 - 61 * xi) / R(216) * T4,
        "longitudinal photon c.t.": (245 - 167 * xi) / R(432) * T4,
        "with lambda(xi) (E13), KS": R(199, 216) * T4}
for nm, z in conv.items():
    v = sp.expand(b2ab.subs(sp.Derivative(zA2, xi), sp.diff(z, xi)).subs(zA2, z).subs({b0: B0}))
    print("  %-28s zA2 = %-26s b2_B - b2_N = %s ;  b2_B = %s" % (nm, z, sp.factor(v), sp.expand(B2N + v)))
print("  NDR input (chiral QED = half of Dirac QED, Gorishny-Kataev-Larin-Surguladze 1991, beta_2 = 2N + 44N^2/9):")
print("     b0 = -2/3 T2, b1 = -2 T4, b2_N = T6 + 11/9 T4 T2   (mu da/dmu = -2a^2(b0 + b1 a + b2 a^2))")
print("  Caveat-(iv)-style term without the -2 b0 c2 xi-dependence would be -2 g1 xi c2' = ",
      sp.factor(sp.expand((-2 * (-B0) * xi * sp.diff(-conv["Paper I/II (KS-type, E5)"] / 2, xi)))),
      "; it is cancelled exactly by -2 b0 (c2(xi) - c2(0)).")

# four loops: the xi dependence appears here first
b3ab = sp.expand(bBa[3] - b3)
P0, P1, P2 = sp.symbols('d0 d1 d2')                       # zA3 = d0 + d1 xi + d2 xi^2 (three-loop conversion)
sub3 = {zA2: A_ + B_ * xi, zA3: P0 + P1 * xi + P2 * xi**2}
b3v = sp.expand(b3ab.subs({sp.Derivative(zA2, xi): B_, sp.Derivative(zA3, xi): P1 + 2 * P2 * xi}).subs(sub3))
print("  b3_B - b3_N (zA2 = A + B xi, zA3 = d0 + d1 xi + d2 xi^2) =", sp.collect(b3v, xi))
print("    xi-dependent part:", sp.factor(sp.expand(b3v - b3v.subs(xi, 0))),
      " -> with Paper I numbers: B = -61/216 T4, b1 = -2 T4: xi-part from two-loop data alone =",
      sp.factor(sp.expand((b3v - b3v.subs(xi, 0)).subs({P2: 0, P1: 0}).subs({B_: -R(61, 216) * T4, b1: B1}))))

# ---------------------------------------------------------------- 3. the photon form factor at three loops
print("\n==== 3. transverse photon form factor, three loops: what a direct computation must show")
L = sp.Symbol('L')       # L = ln(Q^2/mu^2), Q^2 = -k^2 > 0
# NDR: T_N(a, L) = a / a_eff(abar(Q)), a_eff = F(abar) with F(x) = x/T_N(x, 0); abar = a(mu = Q)
t10, t20, t30 = sp.symbols('t10 t20 t30')
F = lambda x: x / (1 + t10 * x + t20 * x**2 + t30 * x**3)
# running: d a/dL = +(1/2)*(-beta) ... mu d/dmu = -2 d/dL at fixed Q:  d abar/dL = -a^2(b0+...)? solve exactly in series:
ab = a
for _ in range(4):        # Picard iteration of abar(L) = a + int_0^L (-abar^2 (b0 + b1 abar + b2 abar^2)) dL
    integrand = ser(-ab**2 * (b0 + b1 * ab + b2 * ab**2), 5)
    ab = ser(a + sp.integrate(integrand, (L, 0, L)), 5)
TN = ser(a / ser(F(ab), 5) , 4)
TN = sp.expand(sp.series(sp.expand(a / F(ab)), a, 0, 4).removeO())
# sanity: one loop  T = 1 + a (t10 - b0 L)
print("  NDR one loop: T = 1 +", sp.factor(TN.coeff(a, 1)), " (b0 = -2/3 T2: log -(2/3)T2 ... per unit a)")
# BMHV: T_B = e^{zA} T_N(a e^{-zA})  (exact consequence of the conversion; photon field rescaled by e^{zA/2})
TB = sp.expand(sp.series(sp.exp(zA2 * a**2) * TN.subs(a, a * sp.exp(-zA2 * a**2)), a, 0, 4).removeO())
for k in (1, 2, 3):
    print("  a^3 L^%d:  T_B - T_N =" % k, sp.simplify(TB.coeff(a, 3).coeff(L, k) - TN.coeff(a, 3).coeff(L, k)))
print("  a^3 L^0:  T_B - T_N =", sp.simplify(TB.coeff(a, 3).coeff(L, 0) - TN.coeff(a, 3).coeff(L, 0)),
      "(+ three-loop conversion zA3, a constant)")
# the same from the BMHV RG equation with beta_B, beta_xi^B (consistency of the bookkeeping):
# (mu d_mu + beta_B d_a + beta_xi^B d_xi)(a/T_B) = 0,  mu d_mu = -2 d_L
betaB = -2 * a**2 * (bBa[0] + bBa[1] * a + bBa[2] * a**2)
bxiB = -2 * xi * (gBa[0] * a + gBa[1] * a**2 + gBa[2] * a**3)
TBl = TB + zA3 * a**3
ae = sp.expand(sp.series(a / TBl, a, 0, 5).removeO())
rge = sp.expand(sp.series(-2 * sp.diff(ae, L) + betaB * sp.diff(ae, a) + bxiB * sp.diff(ae, xi), a, 0, 5).removeO())
rge = sp.expand(rge.subs(sp.Derivative(zA2, xi), sp.Symbol('zA2p')))
print("  BMHV RG equation satisfied by T_B through a^4:", sp.simplify(rge) == 0)
# NDR coefficients needed later
TNs = {k: sp.factor(TN.coeff(a, 3).coeff(L, k)) for k in (1, 2, 3)}
print("  NDR a^3 log coefficients (general):")
for k in (1, 2, 3):
    print("     L^%d: %s" % (k, TNs[k]))
print("\nSummary: abelian three-loop prediction is xi independent; it is the statement that the three-loop log terms of")
print("the renormalized BMHV photon form factor equal the NDR ones at every xi (charge structures T6 and T4 T2),")
print("with b2_B - b2_N = b0 zA2(0) = -(2/3)(199/216) T2 T4 = -199/324 T2 T4 (Paper I/II counterterms).")
