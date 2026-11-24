"""Conversion/locality test and two-loop anomalous dimensions from the RG equation, both schemes.
Reads fermion2.pkl, gluon2.pkl; one-loop renormalised functions recomputed here."""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from diagrams import *
from driver import compute, ep
from expand import xi, L, z2, z3

here = os.path.dirname(os.path.abspath(__file__))
loc = {"xi": xi, "L": L, "z2": z2, "z3": z3, "ep": ep}
ld = lambda f: {s: {c: sp.sympify(v, locals=loc) for c, v in d.items()} for s, d in pickle.load(open(os.path.join(here, f), "rb")).items()}
FE, GL = ld("fermion2.pkl"), ld("gluon2.pkl")
cf = lambda e, p: sp.expand(sp.expand(e).coeff(ep, p))
fin = lambda e: cf(e, 0)
pole = lambda e: cf(e, -1)
R = sp.Rational
out = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
def chk(name, got, want):
    ok = sp.simplify(sp.expand(got - want)) == 0
    say("%-62s %s   [computed %s ; claimed %s]" % (name, "CONFIRMED" if ok else "DISAGREES", sp.factor(got), sp.factor(want)))
    return ok

# ---- one-loop renormalised functions (eps^0), recomputed
def fin1(e): return sp.expand(sp.series(sp.expand(e), ep, 0, 1).removeO().coeff(ep, 0))
s1 = {b: fin1(compute(fermion_oneloop(bm), bm, 1, 1)) for b, bm in (("NDR", False), ("BMHV", True))}
s1["BMHV"] += R(5, 6) + xi / 6                       # BM finite kinetic CT (5+xi)/6
def T1(fn, bm):
    N = compute(fn("P2"), bm, 1, 1); X = compute(fn("P1"), bm, 1, 1)
    return fin1((N - X) / (3 if bm else 3 - 2 * ep))
TYM = T1(lambda w: gluon_ym_oneloop(False, w), False)
TF = {"NDR": T1(lambda w: gluon_fermion_oneloop(False, w), False),
      "BMHV": T1(lambda w: gluon_fermion_oneloop(True, w), True) + R(5, 6) - R(1, 3)}   # finite CT: 5/6 S_GG - 1/6 G d^2 G
say("one loop (renormalised): s1 N =", s1["NDR"], "; s1 B =", sp.collect(s1["BMHV"], L))
say("  T_YM =", sp.collect(TYM, L), "; T_F N =", TF["NDR"], "; T_F B =", TF["BMHV"])
chk("one-loop z_psi = s1_B - s1_N", s1["BMHV"] - s1["NDR"], (7 + 5 * xi) / 6)
chk("one-loop z_G   = T_F,B - T_F,N", TF["BMHV"] - TF["NDR"], R(5, 6))

zpsi, zxi, zG, zg = (7 + 5 * xi) / 6, R(5, 6), R(5, 6), -R(5, 12)
say("\n== (b) locality after the one-loop conversion")
# gluon T, C_A S_2: prediction (zG + 2 zg) T_YM + zxi xi d/dxi T_YM
dT = sp.expand(GL["BMHV"]["T"] - GL["NDR"]["T"])
predT = sp.expand((zG + 2 * zg) * TYM + zxi * xi * sp.diff(TYM, xi))
remT = sp.expand(dT - predT)
chk("gluon T  C_A S_2: L coefficient of B-N", fin(dT).coeff(L, 1), -R(5, 12) * xi)
chk("gluon T  C_A S_2: remainder L-free (L, L^2 coeff at eps^0,-1)", sum(abs(cf(remT, p).coeff(L, k)) for p in (-1, 0) for k in (1, 2)), 0)
chk("gluon T  C_A S_2: remainder pole", pole(remT), xi * (3 * xi - 1) / 72)
chk("gluon T  C_A S_2: remainder constant", fin(remT), (747 + 337 * xi - 30 * xi**2) / R(864))
chk("gluon T  C_A S_2: double pole of B-N", cf(dT, -2), 0)
chk("gluon N  C_A S_2: NDR N identically 0", GL["NDR"]["N"], 0)
chk("gluon N  C_A S_2: BMHV pole", pole(GL["BMHV"]["N"]), (13 + 4 * xi) / R(36))
chk("gluon N  C_A S_2: BMHV N_fin", fin(GL["BMHV"]["N"]), -(73 + 67 * xi) / R(1080))
chk("gluon N  C_A S_2: no L", fin(GL["BMHV"]["N"]).coeff(L, 1), 0)
for col, pred, wp, wc in (("C2^2", zpsi * s1["NDR"], xi * (5 * xi - 1) / 24, (879 * xi**2 + 3212 * xi - 3691) / R(2880)),
                          ("C2CA", 0, -(3 * xi**2 + 9 * xi + 11) / R(18), (66229 + 12762 * xi - 591 * xi**2) / R(17280))):
    d = sp.expand(FE["BMHV"][col] - FE["NDR"][col]); rem = sp.expand(d - pred)
    chk("fermion %s: L coefficient of B-N" % col, fin(d).coeff(L, 1), -xi * (7 + 5 * xi) / 6 if col == "C2^2" else 0)
    chk("fermion %s: remainder L-free" % col, sum(abs(cf(rem, p).coeff(L, k)) for p in (-2, -1, 0) for k in (1, 2)), 0)
    chk("fermion %s: remainder pole" % col, pole(rem), wp)
    chk("fermion %s: remainder constant" % col, fin(rem), wc)
    chk("fermion %s: zeta3, zeta2 cancel in B-N" % col, fin(d).coeff(z3, 1) + fin(d).coeff(z2, 1), 0)

say("\n== (a) poles and two-loop anomalous dimensions (RG equation on renormalised functions)")
CA, C2, S2 = sp.symbols("CA C2 S2")
beta0 = R(11, 3) * CA - R(2, 3) * S2
gG1 = -(13 - 3 * xi) / 6 * CA + R(2, 3) * S2
gpsi1 = xi * C2
def gamma2(f1, f2, g1):
    """[-2 d_L + beta_a d_a + beta_xi d_xi - 2 gamma](1+f) = 0, beta_a = -2 beta0 a^2, beta_xi = -2 gG1 xi a"""
    rest = sp.expand(beta0 * f1 + gG1 * xi * sp.diff(f1, xi) + g1 * f1)
    # O(a^2):  -2 d_L f2 - 2 rest - 2 gamma2 = 0
    g2 = sp.expand(-sp.diff(f2, L) - rest)
    return g2
for sch in ("NDR", "BMHV"):
    f1 = CA * TYM + S2 * TF[sch]
    f2 = CA * S2 * fin(GL[sch]["T"])           # only the C_A S_2 structure is computed
    g2 = gamma2(f1, f2, gG1)
    gCS = sp.expand(g2.coeff(CA, 1).coeff(S2, 1))
    say("  %s gamma_G C_A S_2 = %s" % (sch, sp.factor(gCS)))
    chk("  %s gamma_G C_A S_2 is L independent" % sch, sp.diff(gCS, L), 0)
    chk("  %s gamma_G C_A S_2" % sch, gCS, R(5, 2) if sch == "NDR" else R(5, 4))
    f1 = C2 * s1[sch]
    f2 = C2**2 * fin(FE[sch]["C2^2"]) + C2 * CA * fin(FE[sch]["C2CA"])
    g2 = gamma2(f1, f2, gpsi1)
    a = sp.expand(g2.coeff(C2, 2)); b = sp.expand(g2.coeff(C2, 1).coeff(CA, 1))
    chk("  %s gamma_psi C2^2 (L-indep: %s)" % (sch, sp.diff(a, L) == 0), a, -R(3, 2))
    chk("  %s gamma_psi C2 CA (L-indep: %s)" % (sch, sp.diff(b, L) == 0), b,
        (25 + 8 * xi + xi**2) / 4 if sch == "NDR" else (71 + 27 * xi - 6 * xi**2) / R(36))
# poles vs literature (NDR) and pole-coefficient form of gamma
chk("NDR gluon T C_A S_2 single pole = gamma_G/2 (LV: 5/2 C_A n_f, n_f->S_2)", pole(GL["NDR"]["T"]), R(5, 4))
chk("NDR gluon T C_A S_2 double pole (RG)", cf(GL["NDR"]["T"], -2), -(3 + 2 * xi) / R(6))
chk("NDR fermion C2CA single pole (LV/CR gamma_2 = 25/4+2xi+xi^2/4)/2", pole(FE["NDR"]["C2CA"]), (25 + 8 * xi + xi**2) / R(8))
chk("NDR fermion C2^2 single pole (-3/2)/2", pole(FE["NDR"]["C2^2"]), -R(3, 4))
# Chetyrkin-Retey hep-ph/9910332 App. (SigmaV2), MS-bar, units (alpha_s/pi)^2 -> x16
CRff = 16 * (-R(5, 128) + R(3, 32) * L - xi**2 * L / 16 + xi**2 * L**2 / 32)
CRfa = 16 * (R(41, 64) - R(3, 16) * z3 + R(13, 32) * xi - R(3, 16) * z3 * xi + R(9, 128) * xi**2 - R(25, 64) * L
             - R(7, 32) * xi * L - R(3, 64) * xi**2 * L + R(3, 64) * xi * L**2 + xi**2 * L**2 / 64)
chk("NDR renormalised C2^2 = Chetyrkin-Retey Sigma_V^(2) C_F^2", fin(FE["NDR"]["C2^2"]), CRff)
chk("NDR renormalised C2CA = Chetyrkin-Retey Sigma_V^(2) C_F C_A", fin(FE["NDR"]["C2CA"]), CRfa)
chk("xi=1: BMHV T C_A S_2 (trackL two engines)", fin(GL["BMHV"]["T"]).subs(xi, 1),
    R(2873, 432) + 4 * z3 - R(161, 36) * L + R(5, 6) * L**2)
chk("xi=1: BMHV T pole (KS 23/18)", pole(GL["BMHV"]["T"]).subs(xi, 1), R(23, 18))
open(os.path.join(here, "analysis.out"), "w").write("\n".join(out) + "\n")
