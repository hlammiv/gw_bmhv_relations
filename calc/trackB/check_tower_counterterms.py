"""Track B, Sec. 10 (revision): the hat-momentum tower as a recipe for one-loop symmetry-restoring counterterms.

Model (2109.11042): right-handed fermion, BMHV vertex gbar^mu P_R, d-dimensional kinetic term. Euclidean here:
  S = psibar (dslash + i e Y Abar-slash P_R) psi,   W[A] = -ln det = -Tr ln(1 + S_0 V),  V = i e Y Abar-slash P_R.
In a 4D background each hat-momentum mode is a 4D fermion of mass m = |phat| whose mass term mixes the charged psi_R with
the neutral psi_L.  Because P_R S P_L keeps only the chirality-preserving part S_odd = -i kbar-slash/(k^2) of every
internal propagator,
      W_chiral(m) = (1/2) W_QED(m)|parity-even  +  Delta(m),
      Delta(m) = -(1/2) x [terms of the massive QED loop with >= 2 chirality-flipping (mass) insertions].
int dmu W_QED(m) is ordinary DR QED (gauge invariant).  The gauge NON-invariant part of the BMHV result is therefore
      W_noninv = int dmu_eps(m) Delta(m) = Delta|_{m=0} - [m^0 coefficient of the large-m expansion of Delta]   (Lemma 1)
i.e. minus the non-decoupling constant of a heavy 4D fermion with gauge-breaking mass, and S_fct = -W_noninv.

Parts: A gamma algebra with explicit BMHV matrices (n=2,4); B exact d-dimensional integrals (sympy);
C the 4D large-mass constants, with the 4D regulator dependence; D assembly and comparison with 2109.11042 / Track C.
All integrals are quoted in units 1/(16 pi^2).
"""
import numpy as np, sympy as sp, itertools
from bmhv import Alg

rng = np.random.default_rng(8)
print("A. gamma algebra (explicit matrices)")
for n in (2, 4):
    al = Alg(n); PR = (al.one + al.g5) / 2; PL = (al.one - al.g5) / 2
    k = rng.normal(size=4 + n); p = np.r_[rng.normal(size=4), np.zeros(n)]; kh2 = k[4:] @ k[4:]
    S = lambda q: al.S(q); Sodd = lambda q: -1j * al.bar(q[:4]) / (q @ q); Sev = lambda q: -1j * al.hat(q[4:]) / (q @ q)
    e1 = np.abs(PR @ S(k) @ PL - Sodd(k) @ PL).max()                      # A1: chiral vertices see only S_odd
    # A2: two-point, mu-nu symmetric part
    w2 = 0
    for mu in range(4):
        for nu in range(4):
            ch = lambda a, b: al.tr4(al.g[a] @ PR @ S(k) @ al.g[b] @ PR @ S(k + p))
            qed = lambda a, b: al.tr4(al.g[a] @ S(k) @ al.g[b] @ S(k + p))
            lhs = 0.5 * (ch(mu, nu) + ch(nu, mu)) - 0.25 * (qed(mu, nu) + qed(nu, mu))
            w2 = max(w2, abs(lhs + 2 * kh2 * (mu == nu) / ((k @ k) * ((k + p) @ (k + p)))))
    # A3: four-point at zero momentum, constant A; numerator N(t) = tr[(Aslash P (kbar + t khat))^4], polynomial in t^2
    A = rng.normal(size=4); As = al.bar(A); A2 = A @ A
    def N(kb, t, P):
        M = As @ P @ (al.bar(kb) + t * al.hat(k[4:])); return al.tr4(M @ M @ M @ M).real
    def coeffs(kb, P):   # coefficients of t^0, t^2, t^4
        ts = np.array([0.0, 1.0, 2.0]); vals = np.array([N(kb, t, P) for t in ts])
        return np.linalg.solve(np.vander(ts ** 2, 3, increasing=True), vals)
    kb = k[:4]
    cch = coeffs(kb, PR); cq = coeffs(kb, al.one); d = cch - 0.5 * cq
    e4 = abs(d[2] + 0.5 * 4 * kh2 ** 2 * A2 ** 2)                          # 4 mass insertions: -1/2 * 4 khat^4 (A^2)^2
    avg2 = sum((coeffs(np.eye(4)[a], PR) - 0.5 * coeffs(np.eye(4)[a], al.one))[1] for a in range(4)) / 4   # 2 insertions, 4D average
    # A4: fermion Ward-identity violation: P_R S gbar^rho S P_L - P_R S gbar^rho P_R S P_L = S_even gbar^rho S_even P_L
    q = k + p; w4 = 0
    for rho in range(4):
        lhs = PR @ S(q) @ al.g[rho] @ S(q) @ PL - PR @ S(q) @ al.g[rho] @ PR @ S(q) @ PL
        w4 = max(w4, np.abs(lhs - Sev(q) @ al.g[rho] @ Sev(q) @ PL).max(),
                 np.abs(Sev(q) @ al.g[rho] @ Sev(q) - kh2 * al.g[rho] / (q @ q) ** 2).max(),
                 np.abs(sum(al.g[m] @ al.g[rho] @ al.g[m] for m in range(4)) + 2 * al.g[rho]).max(),
                 np.abs(sum(al.g[a] @ al.g[rho] @ al.g[a] for a in range(4)) / 4 + 0.5 * al.g[rho]).max())   # kbar gbar^rho kbar -> -(kbar^2/2) gbar^rho
    print(f"   n={n}: P_R S P_L = S_odd P_L: {e1:.1e}; 2-pt: chiral - QED/2 = -2 khat^2 delta/(D D'): {w2:.1e}; "
          f"4-pt: khat^4 term {e4:.1e}, khat^2 term after 4D average {abs(avg2):.1e}; fermion WI defect: {w4:.1e}")
    assert max(e1, w2, e4, abs(avg2), w4) < 1e-10

print("B. exact d-dimensional integrals with evanescent numerators (units 1/16pi^2), eps -> 0")
eps, x, p2, mu2, s, C, lam, xi = sp.symbols('epsilon x p2 mu2 s C lambda xi', positive=True)
n = -2 * eps; d = 4 - 2 * eps
def I(a, b, m, Dl):   # 16 pi^2 int d^dl/(2pi)^d (lbar^2)^a (lhat^2)^b/(l^2+Dl)^m
    return 16 * sp.pi ** 2 * sp.gamma(a + 2) * sp.gamma(b + n / 2) / sp.gamma(n / 2) * sp.gamma(m - a - b - d / 2) / (sp.gamma(m) * (4 * sp.pi) ** (d / 2)) * Dl ** (d / 2 + a + b - m)
lim = lambda e_: sp.simplify(sp.limit(sp.simplify(e_), eps, 0))
I2 = sp.integrate(lim(I(0, 1, 2, x * (1 - x) * p2)), (x, 0, 1))      # int khat^2/(k^2 (k+p)^2)
I4 = lim(I(0, 2, 4, mu2)); I4b = lim(I(1, 1, 4, mu2)); F1 = lim(I(0, 1, 3, mu2)); F2 = lim(I(1, 1, 4, mu2))
print(f"   int khat^2/(k^2(k+p)^2) = {I2};  int khat^4/(k^2+mu^2)^4 = {I4};  int khat^2/(k^2+mu^2)^3 = {F1};  int khat^2 kbar^2/(k^2+mu^2)^4 = {F2}")

print("C. 4D heavy-mode constants: m^0 coefficient of the large-m expansion (s = m^2), units 1/16pi^2")
r = sp.symbols('r', positive=True)
rad = lambda f, up=sp.oo: sp.simplify(16 * sp.pi ** 2 * 2 * sp.pi ** 2 / (2 * sp.pi) ** 4 * sp.integrate(f * r ** 3, (r, 0, up)))
# two-point: s * B0_reg(s,p^2), B0_reg = C_reg - int_0^1 ln(s + x(1-x)p^2); C_reg = regulator constant (mass independent)
u = sp.symbols('u', positive=True)   # u = 1/s
g2 = (C - sp.integrate(sp.series(sp.log(1 / u + x * (1 - x) * p2) + sp.log(u), u, 0, 3).removeO() - sp.log(u), (x, 0, 1))) / u
g2s0 = sp.simplify(sp.expand(g2).coeff(u, 0).subs(sp.log(u), 0))
print(f"   two-point: s*B0 = s*C - s ln s + ({g2s0}) + O(1/s):  m^0 coefficient = {g2s0}  (independent of C)")
assert sp.simplify(g2s0 + p2 / 6) == 0 and sp.simplify(I2 + g2s0) == 0
Cs = {"cutoff on k^2": sp.limit(rad(1 / (r ** 2 + s) ** 2, lam) - sp.log(lam ** 2 / s), lam, sp.oo),
      "Pauli-Villars (fixed mass Lambda)": sp.simplify(rad(1 / (r ** 2 + s) ** 2 - 1 / (r ** 2 + lam ** 2) ** 2) - sp.log(lam ** 2 / s))}
print("   regulator constants in B0(p=0) = ln(Lambda^2/s) + c:", {k_: v for k_, v in Cs.items()}, " -> differ by a constant: multiplies s, drops (scaleless)")
# a regulator that DOES matter: cutoff tied to the mode mass, Lambda^2 = lambda * s
D_ = r ** 2 + s
fl = sp.simplify(s * rad(-1 / D_ ** 3 + r ** 2 / D_ ** 4, sp.sqrt(lam * s)))     # coefficient of p^2 in s*B0 with cutoff
print(f"   cutoff Lambda^2 = lambda*s: coefficient of p^2 = {sp.factor(fl)}  -> {sp.limit(fl, lam, sp.oo)} only for lambda -> oo; lambda=1 gives {fl.subs(lam, 1)}")
assert sp.limit(fl, lam, sp.oo) == -sp.Rational(1, 6) and fl.subs(lam, 1) != -sp.Rational(1, 6)
g4 = rad(s ** 2 / D_ ** 4); g4b = rad(s * r ** 2 / D_ ** 4); f1 = rad(s / D_ ** 3); f2 = rad(s * r ** 2 / D_ ** 4)
print(f"   s^2 int 1/(k^2+s)^4 = {g4};  s int 1/(k^2+s)^3 = {f1};  s int k^2/(k^2+s)^4 = {f2}   (4D convergent, regulator free)")
for name, dd, hv in (("I4", I4, g4), ("F1", F1, f1), ("F2", F2, f2)):
    assert sp.simplify(dd + hv) == 0, name
print("   Lemma 1 confirmed in all four cases: d-dim value = g(0) - (m^0 coefficient) with g(0) = 0")

print("D. assembly (W_noninv = int dmu Delta;  S_fct = -W_noninv)")
e, Y = sp.symbols('e Y', positive=True)
# two-point: W_2 = (1/2)Tr(SV)^2; two mass insertions: (1/2)(ie)^2 * 4 delta * m^2 B0 ; Delta_2 = -(1/2) of that
c2 = sp.simplify(-sp.Rational(1, 2) * sp.Rational(1, 2) * (sp.I * e * Y) ** 2 * 4 * I2 / p2)     # W_noninv = c2 * p^2 A.A /(16pi^2)
# four-point: W_4 = (1/4)Tr(SV)^4; four mass insertions: (1/4)(ie)^4 * 4 (A^2)^2 m^4/(k^2+m^2)^4
c4 = sp.simplify(-sp.Rational(1, 2) * sp.Rational(1, 4) * (sp.I * e * Y) ** 4 * 4 * I4)          # W_noninv = c4 (A^2)^2 /(16pi^2)
print(f"   two-point:  W_noninv = ({c2}) p^2 A_mu(-p)A_mu(p)/(16pi^2)   -> paper: -(e^2 Y^2/6) Abar.dbar^2 Abar; Track C: Pi^(mu nu) = 2*c2 = {2*c2/(e*Y)**2} pbar^2 gbar")
print(f"   four-point: W_noninv = ({c4}) (A^2)^2/(16pi^2)              -> paper: +(e^4 Y^4/12)(Abar^2)^2;   Track C: 8*c4 = {8*c4/(e*Y)**4} (gg+gg+gg)")
assert sp.simplify(c2 - e ** 2 * Y ** 2 / 6) == 0 and sp.simplify(c4 - e ** 4 * Y ** 4 / 12) == 0
# fermion: WI defect integrand khat^2 gbar^mu gbar^rho gbar^nu P_R D_munu(k)/(k^2)^2,
#   D_munu = delta/k^2 - (1-xi) k_mu k_nu/k^4  ->  [-2 F1 + (1-xi)/2 * F2] gbar^rho P_R
cf = sp.simplify(-2 * F1 + (1 - xi) / 2 * F2)
print(f"   fermion WI defect: -2*F1 + (1-xi)/2*F2 = {sp.factor(cf)}   -> paper / Track C: (5+xi)/6 in magnitude")
assert sp.simplify(cf - (5 + xi) / 6) == 0
print("   heavy-mode version: -[-2*(1/2) + (1-xi)/2*(1/3)] =", sp.factor(-(-2 * f1 + (1 - xi) / 2 * f2)), " (fermion AND photon of mass m: FDF, not Pauli-Villars)")
print("ALL TOWER-COUNTERTERM CHECKS PASSED")
