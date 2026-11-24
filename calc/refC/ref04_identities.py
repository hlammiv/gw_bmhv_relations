"""Referee check 4: operator identities on random graded matrices (own code), plus two loophole probes.
Blocks ordered (R, L), gamma5 = diag(1,-1).  D0 = odd + even(W);  a odd;  D_B = D0 + P_L a P_R;  D_V = D0 + a.
"""
import numpy as np
rng = np.random.default_rng(20261117)
n = 7; Z = np.zeros((n, n)); Id = np.eye(2*n)
r = lambda: rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
g5 = np.diag([1.]*n + [-1.]*n); PR = (Id+g5)/2; PL = (Id-g5)/2
odd = lambda: np.block([[Z, r()], [r(), Z]]); even = lambda: np.block([[r(), Z], [Z, r()]])
inv = np.linalg.inv
ev = lambda S: (S + g5@S@g5)/2          # gamma5-even part = R/2
od = lambda S: (S - g5@S@g5)/2
D0 = odd() + even(); a = odd()
DB = D0 + PL@a@PR; DV = D0 + a
S0, SB, SV = inv(D0), inv(DB), inv(DV)
RV, RB, R0 = 2*ev(SV), 2*ev(SB), 2*ev(S0)
print("claim-3 identity  P_R(S_V-S_B)P_L = -(1/4) R_V P_R a R_B P_L :", np.abs(PR@(SV-SB)@PL + 0.25*RV@PR@a@RB@PL).max())
print("   it is the resolvent identity S_V-S_B = -S_V (P_R a P_L) S_B   :", np.abs((SV-SB) + SV@PR@a@PL@SB).max())
print("   with P_R S P_R = (R/2) P_R (definition of R)                  :", np.abs(PR@SV@PR - 0.5*RV@PR).max())
print("lemma (ii): P_R S_B P_L built from odd part of S0 only          :", np.abs(PR@SB@PL - PR@inv(Id + od(S0)@PL@a@PR)@od(S0)@PL).max())
# R_B is field dependent:
print("R_B[A] != R_0 (norm of difference)                               :", np.abs(RB-R0).max())
# Probe 1: alternative reading of Conjecture B: take the OPERATOR D' = (odd(S_B) + R_0/2)^(-1) as the definition.
Dp = inv(od(SB) + R0/2)
a2 = odd(); h = 1e-6
def logdet_ratio(make):
    f = lambda t: np.linalg.slogdet(make(t))
    (s1, l1), (s0, l0) = f(h), f(-h)
    return (l1 - l0 + np.log(s1/s0))/(2*h)
dB = logdet_ratio(lambda t: D0 + PL@(a+t*a2)@PR)
def Dprime(t):
    S = inv(D0 + PL@(a+t*a2)@PR); return inv(od(S) + R0/2)
dP = logdet_ratio(Dprime)
print("d/dA log det:  D_B ->", dB, "   D' = (S_chi[A]+R_0/2)^-1 ->", dP)
print("   => as an operator (determinant) definition, 'S_chi[A] + R/2' is NOT standard BMHV; Lemma (ii) covers only")
print("      the reading 'same BMHV vertices/current, modified propagator'.")
# Probe 2: no-go loophole. An R built from evanescent derivatives only commutes with U(xbar):
#   model: space = C^m (xbar-like, gauge acts) (x) C^k (hat-like) ; U = u (x) 1 ; R = 1 (x) rho
m, k = 3, 2
u = np.linalg.qr(rng.normal(size=(m, m)) + 1j*rng.normal(size=(m, m)))[0]
U = np.kron(u, np.eye(k)); Rm = np.kron(np.eye(m), rng.normal(size=(k, k)))
print("loophole: [U(xbar), R(hat only)] =", np.abs(U@Rm - Rm@U).max(), " (field-independent R commuting with all U(xbar) exists,")
print("          e.g. R = 2/(i hat-dslash); the no-go is specific to R = 2 i hat-dslash/d^2 and to x-hat dependent U)")
# Probe 1b: Luscher-type projected currents for D' :  Tr(dD' S' P)  for P = P_L, P_R, versus BMHV current Tr(P_L da P_R S_B)
dDp = (Dprime(h) - Dprime(-h))/(2*h); Sp = inv(Dp)
print("BMHV current Tr(P_L da P_R S_B) =", np.trace(PL@a2@PR@SB))
print("D' projected currents: Tr(dD' S' P_L) =", np.trace(dDp@Sp@PL), "  Tr(dD' S' P_R) =", np.trace(dDp@Sp@PR))
