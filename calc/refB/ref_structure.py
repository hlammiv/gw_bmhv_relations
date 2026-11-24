"""Referee checks of structural claims (independent of calc/trackB).

(1) Hat-measure lemma: exact Mellin continuations for functions OUTSIDE the stated hypotheses (power growth, s*log growth,
    IR-singular), to find the correct general rule.
        I[g] := (4pi)^eps/Gamma(-eps) int_0^oo ds s^(-1-eps) g(s)      (analytic continuation in eps)
(2) Pauli-Villars operator: GW with R=2/m, and the SIGN/complement relation between its Luescher Jacobian and the
    BMHV mode Jacobian (random-matrix algebra).
(3) A background-independent generalisation the author did not consider:
        D' := Dhat S_A Dbar   <=>   D'^{-1} = Dbar^{-1} + Dhat^{-1},     {g5, D'^{-1}} = g5 * (2 Dhat^{-1})
    valid for ARBITRARY backgrounds (no assumption {Dbar,Dhat}=0), with R' = 2 Dhat_A^{-1} ultralocal in xbar.
    det D_A = det Dbar det Dhat / det D'.   Its Luescher Jacobian is again 2Tr[a g5] - Tr[a {g5,D} S].
(4) Blocking with the restriction kernel gives D_eff = alpha Dbar/(Dbar+alpha) = D_PV(alpha) when B S B^+ = Dbar^{-1}.
"""
import numpy as np
from mpmath import mp, mpf, gamma as G, pi as PI, sin, euler, log

mp.dps = 30
print("(1) hat-measure functional on functions outside the lemma's hypotheses")
# Mellin: int_0^oo s^(z-1) (1+s)^(-b) ds = Gamma(z)Gamma(b-z)/Gamma(b);   int s^(z-1) ln(1+s) = pi/(z sin(pi z))
I_pow = lambda b, k, e: (4 * PI) ** e / G(-e) * G(k - e) * G(b - k + e) / G(b)          # g = s^k (1+s)^(-b)
I_log = lambda k, e: (4 * PI) ** e / G(-e) * PI / ((k - e) * sin(PI * (k - e)))         # g = s^k ln(1+s)
rows = [
    ("(1+s)^(1/2)         power growth, no s^0 term at large s; g(0)=1", lambda e: I_pow(mpf(-1) / 2, 0, e), 1),
    ("s^2/(1+s) = s-1+1/(1+s)   linear growth, s^0 coefficient -1; g(0)=0", lambda e: I_pow(1, 2, e), 1),
    ("s^3/(1+s)^2         s - 2 + ...; g(0)=0", lambda e: I_pow(2, 3, e), 2),
    ("s ln(1+s)           s ln s + 1 + ...; g(0)=0", lambda e: I_log(1, e), -1),
    ("(1+s)^(3/2)         g(0)=1, no s^0 term", lambda e: I_pow(mpf(-3) / 2, 0, e), 1),
    ("1/(s(1+s))          IR-singular: g(0) does not exist", lambda e: I_pow(1, -1, e), -1),
    ("s^(-1/2)/(1+s)      IR-singular (integrable)", lambda e: I_pow(1, mpf(-1) / 2, e), 0),
]
for name, f, target in rows:
    vals = [f(mpf(e)) for e in ("1e-2", "1e-4", "1e-6")]
    print(f"   {name:68s} eps->0: {float(vals[-1]):+.6f}   rule g(0) - [s^0 coeff at oo] = {target:+d}")
    assert abs(vals[-1] - target) < 1e-4
e = mpf("1e-5"); v = I_log(0, e)
print(f"   ln(1+s): I = {float(v):+.4f}  vs  -(1/eps + ln 4pi - gamma_E) = {float(-(1 / e + log(4 * PI) - euler)):+.4f}")
print("   => general rule:  I[g] -> g(0) - (coefficient of s^0 in the large-s asymptotic expansion) - c1*(1/eps+ln4pi-gamma_E);")
print("      pure powers s^a (a != 0) and s^a ln s (a != 0) drop out.  'g(0) - g(oo)' is the special case of bounded g.")
print("      The rule FAILS (finite but different answer) if g is singular at s=0: IR-sensitive integrands are excluded.")

print("(2) PV operator and the sign of the mode-by-mode statement (random matrices, g5-graded)")
rng = np.random.default_rng(4)
Nh = 40
g5 = np.diag([1.0] * Nh + [-1.0] * Nh).astype(complex)
X = rng.normal(size=(Nh, Nh)) + 1j * rng.normal(size=(Nh, Nh))
Db = np.block([[np.zeros((Nh, Nh)), X], [-X.conj().T, np.zeros((Nh, Nh))]])          # anti-Hermitian, {g5,Db}=0
a = np.diag(np.tile(rng.normal(size=Nh), 2)).astype(complex)                          # 'alpha', commutes with g5
I = np.eye(2 * Nh)
for m in (0.3, 2.0, 30.0):
    DPV = m * Db @ np.linalg.inv(Db + m * I)
    gw = np.abs(g5 @ np.linalg.inv(DPV) + np.linalg.inv(DPV) @ g5 - (2 / m) * g5).max()
    J_PV = (2 / m) * np.trace(a @ g5 @ DPV)                    # Luescher Jacobian Tr[a g5 R D] of the PV operator, R = 2/m
    f = np.trace(a @ g5 @ (m * m * np.linalg.inv(m * m * I - Db @ Db)))
    print(f"   m={m:5.1f}: |{{g5,D_PV^-1}} - (2/m) g5| = {gw:.1e};  J_PV = {J_PV.real:+.6f},  2Tr[a g5] - 2f = {(2*np.trace(a@g5) - 2*f).real:+.6f},  BMHV mode Jacobian 2f = {2*f.real:+.6f}")
    assert gw < 1e-10 and abs(J_PV - (2 * np.trace(a @ g5) - 2 * f)) < 1e-9
print("   => J_BMHV-mode(m) = 2 Tr[a g5] - J_PV(m): the BMHV mode carries the COMPLEMENT of the PV Luescher Jacobian, not the Jacobian itself;")
print("      the sign is restored only by the measure (int dmu g = g(0)-g(oo)) together with W_BMHV = - int dmu W_PV.")

print("(3) D' = Dhat S_A Dbar for a GENERIC background (Dbar, Dhat do not anticommute)")
Nb, K = 12, 6                                                 # Nb 'xbar sites', K internal (xhat x spin) per chirality
dim = 2 * Nb * K
g5 = np.kron(np.eye(Nb), np.diag([1.0] * K + [-1.0] * K)).astype(complex)
def rand(nr, nc): return rng.normal(size=(nr, nc)) + 1j * rng.normal(size=(nr, nc))
Y = rand(dim, dim); Db = Y - g5 @ Y @ g5                       # {g5,Db}=0, nonlocal in xbar
Dh = np.zeros((dim, dim), complex)                            # [g5,Dh]=0, ULTRALOCAL in xbar (block diagonal), 'field dependent'
for s in range(Nb):
    blk = np.zeros((2 * K, 2 * K), complex); blk[:K, :K] = rand(K, K); blk[K:, K:] = rand(K, K)
    Dh[s * 2 * K:(s + 1) * 2 * K, s * 2 * K:(s + 1) * 2 * K] = blk
al = np.kron(np.diag(rng.normal(size=Nb)), np.eye(2 * K)).astype(complex)
D = Db + Dh; S = np.linalg.inv(D); I = np.eye(dim)
print(f"   |{{Dbar,Dhat}}| = {np.abs(Db @ Dh + Dh @ Db).max():.2f} (generic),  |[alpha,Dhat]| = {np.abs(al @ Dh - Dh @ al).max():.1e}")
Dp = Dh @ S @ Db
Rp = 2 * np.linalg.inv(Dh)
chk = {
    "D' = Dhat S Dbar = Dbar S Dhat": np.abs(Dp - Db @ S @ Dh).max(),
    "D'^-1 = Dbar^-1 + Dhat^-1": np.abs(np.linalg.inv(Dp) - np.linalg.inv(Db) - np.linalg.inv(Dh)).max(),
    "GW: {g5,D'} = D' g5 R' D',  R' = 2 Dhat^-1": np.abs(g5 @ Dp + Dp @ g5 - Dp @ g5 @ Rp @ Dp).max(),
    "[R',g5] = 0 and [R',alpha] = 0 (ultralocal in xbar)": max(np.abs(Rp @ g5 - g5 @ Rp).max(), np.abs(Rp @ al - al @ Rp).max()),
    "Tr[a g5 R' D'] = 2Tr[a g5] - Tr[a {g5,D} S]": abs(np.trace(al @ g5 @ Rp @ Dp) - 2 * np.trace(al @ g5) + np.trace(al @ (g5 @ D + D @ g5) @ S)),
    "log det D = log det Dbar + log det Dhat - log det D'": abs(np.linalg.slogdet(D)[1] - np.linalg.slogdet(Db)[1] - np.linalg.slogdet(Dh)[1] + np.linalg.slogdet(Dp)[1]),
}
for k_, v_ in chk.items():
    print(f"   {k_:58s} {v_:.1e}"); assert v_ < 1e-8
RA = S + g5 @ S @ g5
print(f"   for comparison the author's R_A = g5{{g5,S_A}}: |[R_A,alpha]| = {np.abs(RA @ al - al @ RA).max():.2f} (nonlocal in xbar)")
print("   BUT: the chirally symmetric part of D'^-1 is Dbar^-1, not the g5-odd part of S_A; open fermion lines (S_A) are not constrained.")

print("(4) blocking: if B S_A B^+ = Dbar^-1 (eps->0, restriction kernel), D_eff = (1/alpha + Dbar^-1)^-1 = alpha Dbar/(Dbar+alpha) = D_PV(alpha)")
Db4 = np.block([[np.zeros((Nh, Nh)), X], [-X.conj().T, np.zeros((Nh, Nh))]]); I4 = np.eye(2 * Nh); alpha_blk = 3.0
Deff = np.linalg.inv(I4 / alpha_blk + np.linalg.inv(Db4))
print(f"   |D_eff - D_PV(alpha)| = {np.abs(Deff - alpha_blk * Db4 @ np.linalg.inv(Db4 + alpha_blk * I4)).max():.1e}")
print("ALL REFEREE STRUCTURE CHECKS PASSED")
