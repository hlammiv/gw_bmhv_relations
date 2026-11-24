"""
One-loop fermion vacuum polarization in the BMHV scheme for the two vertex choices
  (RSS)  V^mu = gamma^mu P_L            (Rossi-Sarno-Sisto 1993, eq. A.13; = "Alt" of 2004.14398)
  (BM)   V^mu = P_R gamma-bar^mu P_L     (sterile partner; 2004.14398, 2504.06080, 2610.38618)
Checks:
  A. numeric: Dirac trace reduction in an explicit 6-dim (4+2) Clifford algebra.
  B. symbolic: tensor reduction, comparison with RSS eqs. (3.3)+(3.4) and with the
     pole of 2004.14398 eq. (QGBSE) and its "Alt" variant; finite non-transverse part;
     vertex -> Lagrangian normalisation.
Euclidean conventions; only ratios/structures are compared.  Run: python3 -I vacpol.py
"""
import itertools
import numpy as np
import sympy as sp

# ---------------- A. numeric trace check ----------------
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]]); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1])
def kron(*m):
    out = np.array([[1]])
    for x in m:
        out = np.kron(out, x)
    return out
# 6 Hermitian anticommuting 8x8 matrices
G = [kron(s1, s0, s0), kron(s2, s0, s0), kron(s3, s1, s0), kron(s3, s2, s0), kron(s3, s3, s1), kron(s3, s3, s2)]
for a, b in itertools.product(range(6), repeat=2):
    assert np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * (a == b) * np.eye(8))
g5 = G[0] @ G[1] @ G[2] @ G[3]            # 4-dim gamma5 (Euclidean, g5^2 = 1)
assert np.allclose(g5 @ g5, np.eye(8))
for a in range(4):
    assert np.allclose(g5 @ G[a] + G[a] @ g5, 0)
for a in (4, 5):
    assert np.allclose(g5 @ G[a] - G[a] @ g5, 0)
PL = (np.eye(8) - g5) / 2; PR = (np.eye(8) + g5) / 2
tr1 = 8.0
rng = np.random.default_rng(1)
bar = np.array([1, 1, 1, 1, 0, 0.]); hat = 1 - bar
def sl(v):
    return sum(v[i] * G[i] for i in range(6))
def formula(mu, nu, k, p, choice):
    kb, kh, pb, ph = k * bar, k * hat, p * bar, p * hat
    gb = np.diag(bar); gh = np.diag(hat)
    if choice == "RSS":
        return (tr1 / 2) * (kb[mu] * pb[nu] + p[mu] * kb[nu] - gb[mu, nu] * kb @ pb
                            + kh[mu] * ph[nu] + p[mu] * kh[nu] - gh[mu, nu] * kh @ ph)
    return (tr1 / 2) * (kb[mu] * pb[nu] + pb[mu] * kb[nu] - gb[mu, nu] * kb @ pb)
maxdev = 0
for trial in range(5):
    k = rng.normal(size=6); p = rng.normal(size=6)
    for mu, nu in itertools.product(range(6), repeat=2):
        for choice in ("RSS", "BM"):
            if choice == "RSS":
                V = lambda m: G[m] @ PL
            else:
                V = lambda m: PR @ (G[m] * bar[m]) @ PL
            t = lambda a, b: np.trace(V(mu) @ sl(a) @ V(nu) @ sl(b))
            # only the part symmetric under exchange of the loop vectors survives k^a p^b -> I^{ab}
            lhs = (t(k, p) + t(p, k)) / 2
            rhs = (formula(mu, nu, k, p, choice) + formula(mu, nu, p, k, choice)) / 2
            maxdev = max(maxdev, abs(lhs - rhs))
print("A. trace reduction, max deviation (symmetrised in loop vectors):", maxdev)

# ---------------- B. symbolic tensor reduction ----------------
eps = sp.symbols('epsilon')
q2, qh2 = sp.symbols('q2 qhat2')           # full q^2 and qhat^2 (qbar^2 = q2 - qhat2)
# basis of rank-2 structures
gb, gh, QbQb, QbQh, QhQb, QhQh = sp.symbols('gbar ghat QbQb QbQh QhQb QhQh')
# I^{ab} = int k^a p^b /(k^2 p^2), p = k+q:  = -Gamma(eps) J [ q^2 g^{ab}/(2(1-eps)) + q^a q^b ]
# (common factor -Gamma(eps) J dropped; J -> 1/(6 (16pi^2)) (q^2)^-eps at eps->0)
A = q2 / (2 * (1 - eps))
# projections of I (mu index first): bar-bar, bar-full etc.
def I(pmu, pnu):
    """projection of A g + q q with index projections pmu, pnu in {'b','h','f'}"""
    g = {('b', 'b'): gb, ('h', 'h'): gh, ('b', 'h'): 0, ('h', 'b'): 0,
         ('f', 'b'): gb, ('b', 'f'): gb, ('f', 'h'): gh, ('h', 'f'): gh, ('f', 'f'): gb + gh}[(pmu, pnu)]
    def Q(pr):
        return {'b': ['b'], 'h': ['h'], 'f': ['b', 'h']}[pr]
    qq = 0
    for a in Q(pmu):
        for b in Q(pnu):
            qq += {('b', 'b'): QbQb, ('b', 'h'): QbQh, ('h', 'b'): QhQb, ('h', 'h'): QhQh}[(a, b)]
    return A * g + qq
def trI(pr):
    """ g_{ab} I^{ab} with projector pr: bar -> 4, hat -> -2 eps"""
    dim = {'b': 4, 'h': -2 * eps}[pr]
    q = {'b': q2 - qh2, 'h': qh2}[pr]
    return A * dim + q
# bracket = T^{mu nu}/(tr1/2) after reduction, sign convention: Pi = (-Gamma J) * bracket * norm
RSS = (I('b', 'b') + I('f', 'b') - gb * trI('b')
       + I('h', 'h') + I('f', 'h') - gh * trI('h'))
# note: term p^mu kbar^nu -> I^{nu mu} with nu barred, mu full = I('f','b') with (mu,nu) roles kept
BM = I('b', 'b') + I('b', 'b') - gb * trI('b')
RSS = sp.expand(RSS); BM = sp.expand(BM)
print("B1. RSS-vertex bracket:", sp.collect(sp.simplify(RSS), [gb, gh]))
print("    BM-vertex  bracket:", sp.collect(sp.simplify(BM), [gb, gh]))

# contraction with q_mu: q_mu gbar^{mu nu} = qbar^nu ; q_mu Qx Qy^{mu nu} = (q.x) y^nu
qb_nu, qh_nu = sp.symbols('qbar_nu qhat_nu')
contr = {gb: qb_nu, gh: qh_nu, QbQb: (q2 - qh2) * qb_nu, QbQh: (q2 - qh2) * qh_nu,
         QhQb: qh2 * qb_nu, QhQh: qh2 * qh_nu}
def qdot(expr):
    return sp.collect(sp.simplify(sp.expand(expr.subs(contr, simultaneous=True))), [qb_nu, qh_nu])
print("B2. q_mu * bracket  (RSS):", qdot(RSS))
print("    q_mu * bracket  (BM) :", qdot(BM))

# RSS printed (3.3)+(3.4) in units of C_B (q^2)^-eps, as read from the page image.
# g_{mu nu} = gbar + ghat ; q_mu q_nu = sum of the four Q structures; q_mu qhat_nu = QbQh + QhQh etc.
gfull = gb + gh; qq = QbQb + QbQh + QhQb + QhQh
q_qh = QbQh + QhQh; qh_q = QhQb + QhQh
P1 = 4 * (-q2 * gfull + qq) - 4 * qh2 * gh + 4 * QhQh + 2 * qh2 * gfull - 2 * q_qh + 2 * q2 * gh - 2 * qh_q
P2 = -2 * eps / (1 - eps) * q2 * gfull + 2 * (2 + eps) / (1 - eps) * q2 * gh
print("B3. q_mu P1 (should vanish):", qdot(P1))
diff = sp.simplify(sp.expand(P1 + P2 - 2 * RSS))
print("    RSS(3.3)+(3.4) - 2*bracket =", diff, "  (0 => exact agreement, all orders in eps)")

# Pole parts.  Overall: Pi_pole = (S2/3)(g^2/16pi^2 eps) * bracket|_{eps=0} in the normalisation
# where the 4D transverse piece 2(qq - q^2 g) <-> (2 S2/3)(pbar pbar - pbar^2 gbar) of 2004.14398.
Bpole = sp.expand(RSS.subs(eps, 0)); BMpole = sp.expand(BM.subs(eps, 0))
qbqb_minus = QbQb - (q2 - qh2) * gb
alt_paper = 2 * qbqb_minus - qh2 * gb + (QbQh + 2 * QhQh + QhQb + (q2 - qh2) * gh)   # x S2/3
bm_paper = 2 * qbqb_minus - qh2 * gb                                                 # x S2/3
print("B4. RSS-vertex pole - 2004.14398 'Alt' pole:", sp.simplify(Bpole - alt_paper))
print("    BM-vertex  pole - 2004.14398 eq.(QGBSE) :", sp.simplify(BMpole - bm_paper))

# finite 4D non-transverse piece: coefficient of eps in bracket (times 1/eps from Gamma(eps))
fin_RSS = sp.expand(sp.diff(RSS, eps).subs(eps, 0)); fin_BM = sp.expand(sp.diff(BM, eps).subs(eps, 0))
print("B5. O(eps) part of bracket, RSS:", sp.collect(fin_RSS, [gb, gh]))
print("    O(eps) part of bracket, BM :", sp.collect(fin_BM, [gb, gh]))
print("    4D (hats->0) parts equal:", sp.simplify((fin_RSS - fin_BM).subs({gh: 0, QbQh: 0, QhQb: 0, QhQh: 0, qh2: 0})) == 0)

# normalisation: RSS C_B = (i/2) g^2/(16pi^2) Gamma(eps)/6 + ...; their P = 2 C_B * bracket(-ish).
# 4D finite non-transverse vertex: C_B*(-2 eps) q^2 g -> -(i) g^2/(6*16pi^2) q^2 g  => C_ct = g^2/(6*16pi^2)
# with S2 = Tr(t^a t^b)/delta = 1/2 (RSS App. A).  In 2004.14398 units: vertex = (S2/3) g^2/16pi^2.
S2 = sp.Rational(1, 2)
print("B6. vertex coefficient S2/3 at S2=1/2:", S2 / 3, " (RSS C_ct in units g^2/16pi^2: 1/6)")
# Lagrangian c W box W gives two-point vertex -2c q^2 (two identical fields)
c = sp.symbols('c'); print("    Lagrangian coefficient c with 2c = S2/3:", sp.solve(2 * c - S2 / 3, c)[0],
                           " = S2/6 (2004.14398 / 2109.11042 form); RSS (3.11) writes C_ct = 1/6")
