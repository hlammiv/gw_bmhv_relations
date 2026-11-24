"""Track C, check 5: exact operator identities used in the note, tested on a finite-dimensional
model (random matrices with the right gamma5 grading).  Space = C^N (x) C^2, gamma5 = 1 (x) sigma_z.
  D0 = Dchi0 + W,   {g5,Dchi0}=0, [g5,W]=0     (free BMHV operator: Dchi0 ~ i dbar-slash, W ~ i dhat-slash)
  a  : gauge vertex, {g5,a}=0                   (a ~ e Y Abar-slash)
  D_B = D0 + P_L a P_R                          (standard BMHV chiral coupling)
  D_V = D0 + a                                  (vector-like coupling)
Identities:
 (1) GW with field-independent W:  {g5,D_V} = 2 g5 W;   R_V := g5{g5,S_V} = 2 g5 S_V g5 W S_V
 (2) Luscher objects:  g5hat = g5(1-R_V D_V) = -S_V g5 D_V,  g5hat^2=1,  D_V g5hat = -g5 D_V,
     Phat_R = S_V P_L D_V,   P_L D_V Phat_R = P_L D_V,   Phat_R S_V P_L = S_V P_L
 (3) (ii)==B:  P_R S_B P_L = P_R [ (1 + Schi0 a_R)^(-1) Schi0 ] P_L  with a_R = P_L a P_R and
     Schi0 = gamma5-odd part of S0:  the 1PI content of BMHV never sees R0.
 (4) RR formula:  P_R (S_V - S_B) P_L = -(1/4) R_V P_R a R_B P_L,   R_X = g5{g5,S_X}
 (5) curvature of the projector bundle (Luscher's integrability condition, r.h.s.):
     Tr(Phat [d1 Phat, d2 Phat]) = (1/2) Tr(a1 S_V a2 g5 R_V)   for variations dD_V = a_i
 (6) Jacobian form:  Tr(g5 R_V D_V) = 2 Tr(g5 W S_V)
 (7) no-go: the gamma5-even part of U S_V U^-1 is U (R_V/2) U^-1: covariance of S_V forces
     R_V -> U R_V U^-1, so a field-independent R must commute with gauge transformations.
"""
import numpy as np
rng = np.random.default_rng(7)
N = 6
def rnd(n=N):
    return rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
Z = np.zeros((N, N)); One = np.eye(2*N)
g5 = np.kron(np.diag([1., -1.]), np.eye(N))          # blocks: (R, L)
PR = (One + g5)/2; PL = (One - g5)/2
odd = lambda: np.block([[Z, rnd()], [rnd(), Z]])     # anticommutes with g5
even = lambda: np.block([[rnd(), Z], [Z, rnd()]])    # commutes with g5
inv = np.linalg.inv
acom = lambda A, B: A@B + B@A
com = lambda A, B: A@B - B@A
err = {}
Dchi0, W, a = odd(), even(), odd()
D0 = Dchi0 + W; S0 = inv(D0)
DB = D0 + PL@a@PR; DV = D0 + a
SB, SV = inv(DB), inv(DV)
RV = g5@acom(g5, SV); RB = g5@acom(g5, SB); R0 = g5@acom(g5, S0)
# (1)
err['1a'] = np.abs(acom(g5, DV) - 2*g5@W).max()
err['1b'] = np.abs(RV - 2*g5@SV@g5@W@SV).max()
err['1c'] = np.abs(acom(g5, DV) - DV@g5@RV@DV).max()
# (2)
g5h = g5@(One - RV@DV)
PhR = (One + g5h)/2
err['2a'] = np.abs(g5h + SV@g5@DV).max()
err['2b'] = np.abs(g5h@g5h - One).max()
err['2c'] = np.abs(DV@g5h + g5@DV).max()
err['2d'] = np.abs(PhR - SV@PL@DV).max()
err['2e'] = np.abs(PL@DV@PhR - PL@DV).max()
err['2f'] = np.abs(PhR@SV@PL - SV@PL).max()
# (3)
Schi0 = (S0 - g5@S0@g5)/2
aR = PL@a@PR
err['3'] = np.abs(PR@SB@PL - PR@inv(One + Schi0@aR)@Schi0@PL).max()
# 1PI kernel statement: aR S0 aR = aR Schi0 aR
err['3b'] = np.abs(aR@S0@aR - aR@Schi0@aR).max()
# (4)
err['4'] = np.abs(PR@(SV - SB)@PL + 0.25*RV@PR@a@RB@PL).max()
# (5) finite differences for the curvature
a1, a2 = odd(), odd()
def Ph(t1, t2):
    D = DV + t1*a1 + t2*a2
    return inv(D)@PL@D
h = 1e-5
d1 = (Ph(h, 0) - Ph(-h, 0))/(2*h); d2 = (Ph(0, h) - Ph(0, -h))/(2*h)
lhs = np.trace(PhR@com(d1, d2)); rhs = 0.5*np.trace(a1@SV@a2@g5@RV)
err['5'] = abs(lhs - rhs)/max(1, abs(rhs))
# (6)
err['6'] = abs(np.trace(g5@RV@DV) - 2*np.trace(g5@W@SV))
# (7)
U = np.kron(np.eye(2), np.linalg.qr(rnd())[0])       # commutes with g5
SU = U@SV@inv(U)
err['7'] = np.abs(g5@acom(g5, SU) - U@RV@inv(U)).max()
for k, v in err.items():
    print(f"identity ({k}): deviation {v:.2e}")
assert max(err.values()) < 1e-6
print("all operator identities hold  [all are few-line algebra; they check the note's formulas, not physics]")
