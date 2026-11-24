"""
J13b main computation: two-loop closed-loop insertion of Qt1 = (sbar d)_{V-A}(ubar u)_{V-A} into the gluon
penguin (s -> d g*), HV (BMHV, four-dimensional operator indices = BJLW/trackK2 HV), Feynman + covariant gauge.

Why this class: for the colour-singlet u loop the complete two-loop 1PI s -> d g* amplitude of Qt1 consists of the
four diagrams with the internal gluon between the u loop and the open s-d line (all others vanish by Tr T^a = 0 or
f^{abb} = 0).  By Furry's theorem only the axial part of the u-loop current survives: the class is the AVV
triangle subgraph inserted into a one-loop vertex, i.e. exactly the gamma5-odd closed loop that NDR cannot evaluate.
In HV Fierz symmetry (BJLW hep-ph/9211304 Sec. 5.1, Delta~r_HV = 0) predicts gamma^(1)_HV(Qt1)_P = gamma^(1)_HV(Q1)_P,
i.e. coefficient x = 1 of the penguin vector P (BJLW Table 5, rows (1,3)-(1,6) for every N).

Output: pole and finite parts, checks, x(tau), finite constant.  Units: amplitudes are coefficients of
(q^2 gamma^al - q^al qslash) P_L T^a with a_s = g^2/16pi^2 per loop and the coupling g of the external gluon
stripped; the two-loop class carries the colour factor 1/2 (Tr[T^a T^b] T^b = T^a/2), the calibration Q2 penguin 1.
"""
import sys, os
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from diagrams import bare, pen_full, pen_tree, open1, ndr_open1, SIG, CFOUR, PROJ1
from engine import ep, eta, sA

TYPES = [("d", "A"), ("d", "B"), ("s", "A"), ("s", "B")]
OPT = "4"
D = 4 - 2 * ep


def ser(x, n=1):
    return sp.series(sp.expand(x), ep, 0, n).removeO()


def cf(x, k):
    return sp.nsimplify(sp.expand(ser(x, 2)).coeff(ep, k)) if k != 0 else sp.expand(ser(x, 1)).subs(ep, 0) - 0


def coeffs(x):
    s = sp.expand(sp.series(sp.expand(x), ep, 0, 1).removeO())
    return {k: sp.simplify(s.coeff(ep, k)) for k in (-2, -1, 0)}


def a0(pv, pq):
    """p_s = 0: M = A gbar^al P_L + B q^al qslash P_L;  PV = 8A + 2B, PQ = 2A + 2B (q^2 = 1)."""
    return (pv - pq) / 6, (4 * pq - pv) / 6


# ---- Gram matrix of the O(p_s) projections (four-dimensional, Euclidean) ----
def gram():
    I2 = sp.eye(2); Z = sp.zeros(2)
    sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
    g = [sp.Matrix(sp.BlockMatrix([[Z, -sp.I * s], [sp.I * s, Z]])) for s in sig]
    g.append(sp.Matrix(sp.BlockMatrix([[Z, I2], [I2, Z]])))
    g5 = g[0] * g[1] * g[2] * g[3]
    PL, PR = (sp.eye(4) - g5) / 2, (sp.eye(4) + g5) / 2
    q = [0, 0, 0, 1]
    qs = sum((q[m] * g[m] for m in range(4)), sp.zeros(4))
    d = lambda a, b: 1 if a == b else 0

    def S(j, a, r):
        return [q[r] * g[a], q[a] * g[r], d(a, r) * qs, qs * g[a] * g[r] - g[r] * g[a] * qs, q[a] * q[r] * qs][j]

    def P(i, a, r):
        return [q[r] * g[a], q[a] * g[r], d(a, r) * qs, g[r] * g[a] * qs - qs * g[a] * g[r], q[a] * q[r] * qs][i]
    G = sp.zeros(5)
    for i in range(5):
        for j in range(5):
            G[i, j] = sp.simplify(sum(((P(i, a, r) * PR * S(j, a, r) * PL).trace() for a in range(4) for r in range(4))))
    return G


def main():
    out = []
    pr = lambda *a: (print(*a, flush=True), out.append(" ".join(str(x) for x in a)))
    # ---------------- one loop ----------------
    A1, B1 = a0(open1(OPT, "PV"), open1(OPT, "PQ"))
    An, Bn = (ndr_open1("PV") - ndr_open1("PQ")) / (2 * D - 2), None
    pr("[1] one-loop open Q2 penguin, coefficient of (q^2 g^al - q^al qslash)P_L T^a (a_s units):")
    pr("    HV :", ser(A1, 2), "   NDR:", ser(An, 2))
    pr("    F_P = 1 + c ep:  HV c =", sp.nsimplify(ser(A1 * ep / ser(A1 * ep, 1).subs(ep, 0), 2).coeff(ep, 1)),
       "  NDR c =", sp.nsimplify(ser(An * ep / ser(An * ep, 1).subs(ep, 0), 2).coeff(ep, 1)),
       "  (Ciuchini et al. hep-ph/9304257 eq. fpfp: 5/3, 2/3)")
    pr("    NDR/HV =", sp.series(An / A1, ep, 0, 3))
    p1 = coeffs(A1)[-1]
    Aq, _ = a0(pen_tree(OPT, "PV"), pen_tree(OPT, "PQ"))
    pr("    closed one-loop of the same Dirac structure (HV), sA = 1:", ser(Aq.subs(sA, 1), 2),
       "  equal to open (HV Fierz):", sp.simplify(ser(Aq.subs(sA, 1) - A1, 2)) == 0)
    pr("    pole p1 =", p1, " <-> gamma0(Q2 -> P) = 2/3, i.e. one P unit = -3 p1 =", -3 * p1)
    # ---------------- two loops ----------------
    col = sp.Rational(1, 2)
    G = gram()
    Gi = G.inv()
    pr("[2] Gram matrix of the O(p_s) projections:", G.tolist())
    tot0 = {}
    totB = 0
    totB0 = 0  # variant: p_s = 0 coefficient A only, no on-shell reduction of the O(p_s) structures
    totC = 0
    rows = {}
    for t in TYPES:
        sd, o = t
        s1, s2 = SIG[t]
        Ab, Bb = a0(bare(sd, o, OPT, "PV"), bare(sd, o, OPT, "PQ"))
        pi = sp.Matrix([bare(sd, o, OPT, p) for p in ("P1", "P2", "P3", "P4", "P5")])
        c = Gi * pi
        aphys = Ab - c[0] / 2 + c[3]
        Pf, Pfq = a0(pen_full(sd, o, OPT, "PV"), pen_full(sd, o, OPT, "PQ"))
        AC = -sp.Rational(s1 * s2, 4) / ep * Pf + eta * s1 * s2 / ep * Aq
        rows[t] = dict(Ab=Ab, Bb=Bb, c=c, aphys=aphys, Pf=Pf, AC=AC)
        totB += col * aphys
        totB0 += col * Ab
        totC += col * AC
        pr("  type", t, ": bare p_s=0 A =", {k: v for k, v in coeffs(Ab).items()})
        pr("            transversality A+B =", {k: v for k, v in coeffs(Ab + Bb).items()})
        pr("            O(p_s) coefficients (S1..S5) poles:", [coeffs(ci)[-1] for ci in c],
           " double:", [coeffs(ci)[-2] for ci in c])
        pr("            counterterm A_C =", {k: v for k, v in coeffs(AC).items()})
    R = sp.expand(totB + totC)
    RV = sp.expand(R.coeff(sA, 0)); RA = sp.expand(R.coeff(sA, 1))
    pr("[3] vector part of the u loop (Furry, must vanish):", coeffs(RV))
    pr("    gauge dependence (eta) of the axial part:", {k: sp.expand(v).coeff(eta) for k, v in coeffs(RA).items()})
    RA1 = RA.subs(sA, 1)
    cR = coeffs(RA.subs(eta, 0))
    pr("    renormalized (minimal, d-dim counterterm) axial class: ", cR)
    # double pole check: Ghat22(Qt1 -> P) = -(1/8) (gamma0^2)_{1P} = -(1/2) P-unit = -(1/2)(-3 p1)
    pr("    double pole / p1 =", sp.simplify(cR[-2] / p1), "  RG prediction: 3/2")
    pr("    bare double pole / CT double pole =", sp.simplify(coeffs(sp.expand(totB).subs(eta, 0).coeff(sA, 1))[-2] /
                                                     coeffs(sp.expand(totC).subs(eta, 0).coeff(sA, 1))[-2]), "  (R-operation: -1/2)")
    trs = sum(col * (rows[t]["Ab"] + rows[t]["Bb"]) for t in TYPES)
    pr("    summed transversality A+B (p_s = 0, bare):", coeffs(trs))
    csum = [sum(col * rows[t]["c"][j] for t in TYPES) for j in range(5)]
    pr("    summed O(p_s) poles S1..S5:", [coeffs(c)[-1] for c in csum], " double:", [coeffs(c)[-2] for c in csum],
       " (gauge invariance: S2 = S3; locality: S5 = 0)")
    # evanescent bookkeeping: E = full - c(1 + b ep) Q;  gamma1 = -4 b2 + 2 sum kappa phi_E
    pq = coeffs(Aq.subs(sA, 1))
    b16, b4 = sp.symbols("b16 b4")
    corr_b2 = 0
    corr_E = 0
    for t in TYPES:
        s1, s2 = SIG[t]
        kap = -sp.Rational(s1 * s2, 4) * col
        cc = CFOUR[t]
        bb = b16 if cc == 16 else b4
        pf = coeffs(rows[t]["Pf"].subs(sA, 1))
        pr("    type", t, ": Pen[full] pole/(c Pen[Q] pole) =", sp.simplify(pf[-1] / (cc * pq[-1])),
           "  phi_full =", pf[0], " c phi_Q =", cc * pq[0])
        corr_b2 += -kap * cc * bb * pq[-1]
        corr_E += 2 * kap * (pf[0] - cc * pq[0] - cc * bb * pq[-1])
    b2 = cR[-1] + corr_b2
    gam1 = sp.expand(-4 * b2 + corr_E)
    unit = -3 * p1
    x = sp.simplify(gam1 / unit)
    tau = sp.Symbol("tau")
    xt = sp.simplify(x.subs({b16: -tau / 8, b4: -(2 - tau) / 2}))
    pr("[4] gamma^(1)_HV(Qt1 -> P) / P-unit, general evanescent eps-coefficients b16, b4:", sp.expand(x))
    pr("    HV(tau) (trackK2: same-order 16 + tau n, reversed 4 + (2 - tau) n, n = -2 ep):  x(tau) =", xt)
    pr("    BJLW HV (tau = 2): x =", xt.subs(tau, 2), "   BJLW Table 5 HV row Q1: x = 1 for all N")
    pr("    without the evanescent finite subtraction (pure d-dim counterterm, E kept): x =",
       sp.simplify(-4 * cR[-1] / unit))
    pr("    NDR, naive anticommuting gamma5 (closed gamma5-odd traces = 0): the class vanishes, x = 0;"
       " BJLW NDR via Fierz (eq. 5.9): x = -7/3 + 2 = -1/3")
    kcb = sum(-sp.Rational(SIG[t][0] * SIG[t][1], 4) * col * CFOUR[t] * (b16 if CFOUR[t] == 16 else b4) for t in TYPES)
    fstd = sp.expand(cR[0] - kcb * pq[0])
    r2 = sp.simplify((fstd / unit).subs({b16: -tau / 8, b4: -(2 - tau) / 2}))
    pr("    one-loop check of the r normalization: r_HV(Q2)_P =", coeffs(A1)[0] / unit, " r_NDR(Q2)_P =", coeffs(An)[0] / unit, " (Delta r = -1/3, BJLW eq. 3.13)")
    pr("[6] two-loop scheme constant r^(2)_HV(Qt1 -> P) in BJLW units (<Q> = [1 + a r]<Q>_tree, P vector), HV(tau),"
       " Feynman = any gauge, p_s = 0, q^2 = mu^2:", r2, " ; tau = 2:", sp.nsimplify(r2.subs(tau, 2)), "=", sp.N(r2.subs(tau, 2)))
    # ---- sensitivity to the on-shell reduction: same chain with the p_s = 0 coefficient alone ----
    cR0 = coeffs(sp.expand(totB0 + totC).coeff(sA, 1).subs(eta, 0))
    gam10 = sp.expand(-4 * (cR0[-1] + corr_b2) + corr_E)
    x0 = sp.simplify((gam10 / unit).subs({b16: -tau / 8, b4: -(2 - tau) / 2}))
    r20 = sp.simplify((sp.expand(cR0[0] - kcb * pq[0]) / unit).subs({b16: -tau / 8, b4: -(2 - tau) / 2}))
    pr("[7] variant without BJLW's on-shell rules (p_s = 0 coefficient alone, V3, V5 dropped): poles", cR0,
       " x(tau) =", x0, " (tau = 2:", x0.subs(tau, 2), ", BJLW: 1)  r2(tau) =", r20)
    pr("    i.e. x = 1 at tau = 2 needs the V5 -> V1 rule; r^(2) is not a scheme constant (convention dependent)")
    r1q2 = coeffs(A1)[0] / unit
    pr("    analytic tau slope: d r2/d tau = d(delta r_{Qt1 Qt2})/d tau * r1_HV(Qt2 -> P) = 1 *", r1q2,
       " ; computed:", sp.diff(r2, tau), " match:", sp.simplify(sp.diff(r2, tau) - r1q2) == 0)
    pr("[5] finite part of the renormalized class (Feynman gauge, p_s = 0, q^2 = mu^2, minimal d-dim CT), in a_s^2:",
       sp.nsimplify(cR[0]), "=", sp.N(cR[0]))
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "penguin2l.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
