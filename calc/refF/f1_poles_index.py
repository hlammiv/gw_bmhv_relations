"""Referee F, script 1: pole structure of D', mass sum rules, index.   Run: python3 f1_poles_index.py
Euclidean conventions of Track A, used for both 2D and 4D (only Dq^2 enters):
   S' = Dq (Dq^2 - m^2)^{-1} + i rho m ghat,   D' = S'^{-1},   Lam = -Dq^2 >= 0,  m = |khat|.
(Track C: t = m^2, lambda = rho, m_-^2 = M1^2, m_+^2 = M2^2.)
"""
import sympy as sp, numpy as np
L, m, rho = sp.symbols('Lambda m rho', positive=True)
# S'^2 = Dq^2 X^2 - rho^2 m^2 with X = (Dq^2 - m^2)^{-1}: -S'^2 = Lam/(Lam+m^2)^2 + rho^2 m^2
negS2 = L/(L + m**2)**2 + rho**2*m**2
num = sp.expand(sp.together(negS2).as_numer_denom()[0])            # Lam + rho^2 m^2 (Lam+m^2)^2
z = sp.Symbol('z')
roots = sp.solve(sp.Eq(num.subs(L, -z), 0), z)                      # Lam = -M1^2, -M2^2
M1sq, M2sq = sorted([sp.simplify(r) for r in roots], key=lambda e: float(e.subs({m: .1, rho: 1})))
print("zeros of S'^2 (= poles of D') at Lam = -M^2 with M^2 =", M1sq, ",", M2sq)
print("  M1^2 M2^2 - m^4      =", sp.simplify(M1sq*M2sq - m**4), "   (M1 M2 = m^2;  w+ w- = 1)")
sumM = sp.simplify(M1sq + M2sq)
print("  M1^2 + M2^2          =", sumM)
print("  PV sum rules with weights (+2,-1,-1) on (m, M1, M2):")
print("     sum c_i        = 0")
print("     sum c_i M_i^2  =", sp.simplify(2*m**2 - sumM), "   <-- NOT zero: second PV condition fails")
print("  small m:  M1^2 ~", sp.series(M1sq, m, 0, 8).removeO().as_leading_term(m), "   M2^2 ~", sp.series(M2sq, m, 0, 0).removeO() if False else "1/(rho^2 m^2)",
      ";  numerically m=1e-2, rho=1:", [float(e.subs({m: 1e-2, rho: 1})) for e in (M1sq, M2sq)])
# no-go remark: polynomial D at fixed khat => S -> 0 at large pbar => {g5,S} = g5 R -> 0 => polynomial R = 0.
pb2 = sp.symbols('pb2', positive=True)
Dnorm2 = sp.simplify(((pb2 + m**2)**2*(pb2 + rho**2*m**2*(pb2 + m**2)**2))/(pb2 + rho**2*m**2*(pb2 + m**2)**2)**2)  # |D'_0|^2
print("  |D'_0|^2 at large pbar ->", sp.limit(Dnorm2, pb2, sp.oo), "  (bounded: D' cannot be a polynomial; it is rational with poles at pbar^2=-M1^2,-M2^2)")
print("  |D'_0|^2 at pbar = 0   =", sp.simplify(Dnorm2.subs(pb2, 0)), "  (NOT m^2: D' != D_BMHV at low momentum; D'->pbar-slash only in the window M1^2 << pbar^2 << M2^2)")

# ---- index: Tr[g5 R D'] in a matrix model with n+ != n- (Dq has |n+ - n-| exact zero modes)
print("\nIndex test (finite matrix model, Dq with exact chiral zero modes):")
rng = np.random.default_rng(5)
def model(npl, nmi, mm, rr):
    b = rng.normal(size=(npl, nmi)) + 1j*rng.normal(size=(npl, nmi))
    Dq0 = np.block([[np.zeros((npl, npl)), b], [-b.conj().T, np.zeros((nmi, nmi))]])    # anti-Hermitian, g5-odd
    g50 = np.diag([1.]*npl + [-1.]*nmi)
    t3 = np.diag([1., -1.]); t1 = np.array([[0, 1.], [1, 0]])
    Dq = np.kron(Dq0, t3); g5 = np.kron(g50, np.eye(2)); gh = np.kron(np.eye(npl + nmi), t1)
    one = np.eye(2*(npl + nmi))
    assert np.allclose(Dq@gh + gh@Dq, 0) and np.allclose(g5@gh, gh@g5) and np.allclose(g5@Dq, -Dq@g5)
    S = Dq@np.linalg.inv(Dq@Dq - mm**2*one) + 1j*rr*mm*gh
    D = np.linalg.inv(S); R = 2j*rr*mm*gh
    gw = np.abs(g5@D + D@g5 - D@g5@R@D).max()
    return np.trace(g5@R@D).real, np.trace(g5).real, gw, np.abs(np.linalg.eigvals(D)).min()
for (npl, nmi) in ((7, 7), (9, 6), (5, 8)):
    for (mm, rr) in ((0.3, 0.8), (1e-2, 0.8), (2.0, 5.0)):
        tr, t5, gw, dmin = model(npl, nmi, mm, rr)
        print(f"  n+={npl} n-={nmi} m={mm:<5} rho={rr}:  Tr[g5 R D'] = {tr:+.10f}   Tr g5 = {t5:+.0f}   GW viol {gw:.1e}   min|eig D'| = {dmin:.3g}")
print("  => Tr[g5 R D'] = 2 Tr g5 exactly (Tr g5 = 2(n+-n-) incl. the tau doubling), for every m and rho.")
print("     The zero modes of Dq contribute M2^2/(0+M2^2) - M1^2/(0+M1^2) = 0: the two ghosts cancel mode by mode.")
print("     D' has NO zero modes for m != 0 (it equals 1/(i rho m ghat) on ker Dq): index(D') = 0.")
print("     With Tr g5 := 0 (Track C) the space-integrated Luscher density vanishes identically at every khat != 0.")
