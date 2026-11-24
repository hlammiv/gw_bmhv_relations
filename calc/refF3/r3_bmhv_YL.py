"""R3 (referee 3, part C): where the BMHV fermionic remainder (5+xi)/6 comes from, as a function of the partner charge Y_L.

Set-up of Ebert-Kuhler-Stockinger-Weisswange 2411.02543 (eq. Lfermion with Y_LR = Y_RL = 0):
  one D-dimensional Dirac field, kinetic term psibar i dslash psi fully D-dimensional (propagator qslash/q^2, q = qbar + qhat),
  photon propagator D-dimensional, D_ab(k) = [delta_ab - (1-xi) k_a k_b/k^2]/k^2, but ONLY the 4-dim components couple:
  vertex  V^mu = gammabar^mu (Y_R P_R + Y_L P_L).      Y_L = 0: sterile partner (standard BMHV chiral QED);  Y_L = Y_R: their Sec. 6.1.
External right-handed fermion with 4-dim momentum p, zero momentum transfer.  q = p - k.

(1) Integrand-level identity, checked with an explicit realisation of the BMHV algebra (D = 6: 8x8 hermitian gammas,
    gamma5 = g1 g2 g3 g4 anticommutes with gammabar, commutes with gammahat):
       Lam^mu - Y_R (-dSigma/dp_mu)  =  Y_R^2 (Y_L - Y_R) * gbar^a qhat-slash gbar^mu qhat-slash gbar^b D_ab / q^4  P_R
                                     = -Y_R^2 (Y_L - Y_R) * qhat^2 gbar^a gbar^mu gbar^b D_ab / q^4  P_R .
    (projected on external right-handed states, P_L ... P_R).  The whole Ward-identity violation is the chirality-flip term R -> L -> R with the external photon attached to the partner,
    weighted by the charge MISMATCH Y_L - Y_R.  It does not depend on whether the photon propagates in 4 or D dimensions
    (that only decides whether khat flows through the fermion line at all).
(2) Integrated: int d^Dk/pi^(D/2) of the right-hand side, n = D-4 -> 0  (n x 1/n):
       Feynman part:  -2 * [ -(n/2) Gamma(-n/2) int dx (1-x) ... ] ->  coefficient  -1 * (-1) ...
    closed forms (Feynman parameters, <khat^2> = n/D l^2, <khat^2 kbar^a kbar^b> = n/(D(D+2)) l^4 delta^ab):
       F(n) = n Gamma(-n/2) B(1+n/2, 2+n/2)        -> -1          [times gbar^a gbar^mu gbar_a = -2 gbar^mu -> +... see below]
       G(n) = (n/4) Gamma(-n/2) B(2+n/2, 2+n/2)    -> -1/12
    => [Lam - Y_R(-dSigma/dp)] = (Y_R - Y_L) Y_R^2 * (5+xi)/6 * gbar^mu P_R  (in units of the common loop factor),
    i.e. exactly the structure (5+xi)/6 g^3 (Y_R - Y_L) Y_R^2 of 2411.02543 eq. (Sfct_YLYR_1-Loop).
"""
import sys, numpy as np, sympy as sp
rng = np.random.default_rng(7)
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1.]).astype(complex); I = np.eye(2)
def kr(*a):
    m = np.array([[1.0+0j]])
    for b in a: m = np.kron(m, b)
    return m
g = [kr(X, I, I), kr(Y, I, I), kr(Z, X, I), kr(Z, Y, I), kr(Z, Z, X), kr(Z, Z, Y)]     # Cl(6), Euclidean, hermitian
for a in range(6):
    for b in range(6):
        assert np.allclose(g[a]@g[b] + g[b]@g[a], 2*(a == b)*np.eye(8))
g5 = g[0]@g[1]@g[2]@g[3]; g5 = g5/np.sqrt((g5@g5)[0, 0])
assert np.allclose(g5@g5, np.eye(8))
for a in range(4): assert np.allclose(g5@g[a] + g[a]@g5, 0)
for a in (4, 5): assert np.allclose(g5@g[a] - g[a]@g5, 0)
PR = (np.eye(8)+g5)/2; PL = (np.eye(8)-g5)/2
sl = lambda v: sum(v[a]*g[a] for a in range(len(v)))
ok = True; worst = 0; worstB = 0
for trial in range(20):
    YR, YL, xi = rng.uniform(-2, 2), rng.uniform(-2, 2), rng.uniform(0, 3)
    if trial == 0: YL = 0.0
    if trial == 1: YL = YR
    p = np.concatenate([rng.normal(size=4), [0, 0]]); k = rng.normal(size=6); q = p - k; q2 = q@q; k2 = k@k
    V = [g[a]@(YR*PR + YL*PL) for a in range(4)]
    Dab = np.array([[((a == b) - (1-xi)*k[a]*k[b]/k2)/k2 for b in range(4)] for a in range(4)])
    S = sl(q)/q2
    qh = np.concatenate([np.zeros(4), q[4:]]); qhat2 = qh@qh
    for mu in range(4):
        Lam = PL@sum(Dab[a, b]*V[a]@S@V[mu]@S@V[b] for a in range(4) for b in range(4))@PR      # ubar_R ... u_R
        # -dSigma/dp_mu at the integrand level: d/dp_mu S(q) = -S gbar^mu S
        mdS = PL@sum(Dab[a, b]*V[a]@(S@g[mu]@S)@V[b] for a in range(4) for b in range(4))@PR
        rhs = YR**2*(YL-YR)*PL@sum(Dab[a, b]*g[a]@sl(qh)@g[mu]@sl(qh)@g[b] for a in range(4) for b in range(4))@PR/q2**2
        rhs2 = -YR**2*(YL-YR)*qhat2*PL@sum(Dab[a, b]*g[a]@g[mu]@g[b] for a in range(4) for b in range(4))@PR/q2**2
        worst = max(worst, abs(Lam - YR*mdS - rhs).max(), abs(rhs - rhs2).max())
        if trial == 1: worstB = max(worstB, abs(Lam - YR*mdS).max())
    # numerical check of S gbar S = -dS/dp
    h = 1e-6; e0 = np.zeros(6); e0[0] = h
    assert abs((sl(q+e0)/((q+e0)@(q+e0)) - sl(q-e0)/((q-e0)@(q-e0)))/(2*h) + S@g[0]@S).max() < 1e-6
good = worst < 1e-12; ok &= good
print(f"(1) integrand identity  Lam - Y_R(-dSigma/dp) = Y_R^2 (Y_L - Y_R) [gbar qhat gbar^mu qhat gbar] D/q^4 P_R : max dev {worst:.1e}  {'OK' if good else 'FAIL'}")
print(f"    Y_L = Y_R with 4-dim vertex (2411.02543 Sec. 6.1): Lam - Y_R(-dSigma/dp) = {worstB:.1e} identically at the integrand level")

n = sp.symbols('n')
Bf = lambda a, b: sp.gamma(a)*sp.gamma(b)/sp.gamma(a+b)
F = n*sp.gamma(-n/2)*Bf(1+n/2, 2+n/2)           # 2 * int k^hat^2/(k^2 q^4)  -> gbar^a gbar^mu gbar_a = -2 gbar^mu absorbed below
Gc = (n/4)*sp.gamma(-n/2)*Bf(2+n/2, 2+n/2)      # coefficient of delta^ab in int khat^2 kbar^a kbar^b/(k^4 q^4)
F0 = sp.limit(F, n, 0); G0 = sp.limit(Gc, n, 0)
xi = sp.symbols('xi')
# rhs2 = -(Y_L-Y_R) Y_R^2 qhat^2 [ gbar^a gbar^mu gbar_a/k^2 - (1-xi) kbar-slash gbar^mu kbar-slash / k^4 ] / q^4
#   Feynman: gbar^a gbar^mu gbar_a = -2 gbar^mu;  int qhat^2/(k^2 q^4) = (n/2) Gamma(-n/2) B(1+n/2,2+n/2) (p^2)^(n/2) = F/2
#   gauge:   int qhat^2 kbar^a kbar^b/(k^4 q^4) -> Gc delta^ab,  gbar^a gbar^mu gbar_a = -2 gbar^mu
coef = -(-2*F0/2 - (1-xi)*(-2)*G0)                   # multiplies (Y_L - Y_R) Y_R^2 gbar^mu P_R
print(f"(2) n x 1/n:  F(0) = {F0},  G(0) = {G0};   Lam - Y_R(-dSigma/dp) -> (Y_L - Y_R) Y_R^2 * [{sp.simplify(coef)}] gbar^mu P_R")
good = sp.simplify(coef + (5+xi)/6) == 0; ok &= bool(good)
print(f"    = (Y_R - Y_L) Y_R^2 (5+xi)/6 gbar^mu P_R   {'OK' if good else 'FAIL'}   [Y_L=0: (5+xi)/6 Y_R^3;  Y_L=Y_R: 0;  matches 2411.02543 eq. Sfct_YLYR_1-Loop]")
# numerical confirmation of the two Feynman-parameter closed forms by direct proper-time integration at n = -0.3 (p^2 = 1)
from scipy import integrate, special
nn = -0.3
# int d^Dk/pi^(D/2) khat^2/(k^2 q^4) = (n/2) int ds dt t (s+t)^(-3-n/2) exp(-st/(s+t))      [khat^2 -> (n/2)/(s+t)]
u = np.arange(-150, 150.01, 0.1); S_, T_ = np.exp(u)[:, None], np.exp(u)[None, :]      # trapezoid in ln s, ln t
val = (nn/2)*np.sum(S_*T_*T_*(S_+T_)**(-3-nn/2)*np.exp(-S_*T_/(S_+T_)))*0.01
cf = (nn/2)*special.gamma(-nn/2)*special.beta(1+nn/2, 2+nn/2)
good = abs(val/cf-1) < 1e-8; ok &= good
print(f"    check at n=-0.3: int khat^2/(k^2 q^4) by proper time = {val:.8f}, closed form F/2 = {cf:.8f}  {'OK' if good else 'FAIL'}")
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)
