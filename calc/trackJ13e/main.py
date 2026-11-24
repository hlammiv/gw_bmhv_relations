"""
J13e main: two-loop penguin-class insertions in HV(tau) and NDR with the split-BMHV engine.

usage: python3 -I main.py SECTION       SECTION in  one | open | closed | la | all
  one    : one-loop calibration (open/closed penguins, HV/NDR), Gram matrix
  open   : open (non-closed) insertion of Q1 (VLL) and of Qt5 = -2(sbar P_R u)(ubar P_L d) into s -> d g*, HV(tau), NDR
  closed : closed-loop insertion of Qt1 (V-A loop, = J13b class, independent engine) and Q5 (V+A loop), HV(tau)
  la     : two-gluon L x A class (four-quark, IR rearranged; pole only), open Q1/Qt5 in HV and NDR, closed Qt1/Q5 in HV
Units: P-units as J13b (unit = -3 p1, p1 = pole of the one-loop open Q2 penguin, gamma0(Q2 -> P) = 2/3);
<Q> = [1 + a r + a^2 r2] <Q>_tree;  gamma^(1) = 4 Z^(2,1) - 2 Z^(1,1)_QE Z^(1,0)_EQ  (GH).
Each section writes main_<SECTION>.out.
"""
import sys, os
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from diagrams import (a0, open_pen, closed_pen, open_bare, open_pen_full, open_pen_tree, OPEN_TYPES, OPEN_INFO,
                      cl_bare, cl_pen_full, cl_pen_tree, CL_TYPES, CL_SIG, CL_SAME, la_open, la_closed, LA_TYPES,
                      PROJ1, ops)
from hvsplit import ep, eta, sA

HERE = os.path.dirname(os.path.abspath(__file__))
tau = sp.Symbol("tau")
OUT = []


def pr(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def coeffs(x, kmin=-2):
    s = sp.expand(sp.series(sp.expand(x), ep, 0, 1).removeO())
    return {k: sp.nsimplify(sp.simplify(s.coeff(ep, k))) if k != 0 else sp.simplify(s.coeff(ep, 0)) for k in range(kmin, 1)}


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
    Sj = lambda j, a, r: [q[r] * g[a], q[a] * g[r], d(a, r) * qs, qs * g[a] * g[r] - g[r] * g[a] * qs, q[a] * q[r] * qs][j]
    Pi = lambda i, a, r: [q[r] * g[a], q[a] * g[r], d(a, r) * qs, g[r] * g[a] * qs - qs * g[a] * g[r], q[a] * q[r] * qs][i]
    G = sp.zeros(5)
    for i in range(5):
        for j in range(5):
            G[i, j] = sp.simplify(sum(((Pi(i, a, r) * PR * Sj(j, a, r) * PL).trace() for a in range(4) for r in range(4))))
    return G


GI = None


def unitp():
    A1, _ = a0(open_pen_tree("VLL", "PV", "HV"), open_pen_tree("VLL", "PQ", "HV"))
    p1 = coeffs(A1)[-1]
    return p1, -3 * p1


def one():
    pr("== one loop (split-BMHV engine) ==")
    for op in ("VLL", "SLR"):
        for sch in ("HV", "NDR"):
            A, B = a0(open_pen_tree(op, "PV", sch), open_pen_tree(op, "PQ", sch))
            c = coeffs(A, -1)
            pr("  open %s %s: A = %s/ep + %s ; r^(1)(->P) = %s ; A+B = %s" % (op, sch, c[-1], c[0], sp.nsimplify(c[0] / unitp()[1]),
                                                                          sp.simplify(sp.series(A + B, ep, 0, 1).removeO())))
    A, B = a0(cl_pen_tree("PV"), cl_pen_tree("PQ"))
    c = coeffs(A, -1)
    pr("  closed (sbar d)(ubar u)_{V-+A} HV, sA symbolic: A = %s/ep + %s (sA-independent: vector loop)" % (c[-1], c[0]))
    pr("  (Ciuchini et al. eq. fpfp: F_P^HV = 1 + 5ep/3, F_P^NDR = 1 + 2ep/3; J13b: HV 2i/3(1/ep + 5/3), NDR 2i/3(1/ep + 2/3))")
    pr("  Gram matrix of the O(p_s) projections:", gram().tolist())


# ------------------------------------------------------------------ open insertion
EVAN = {  # (operator, scheme, line type) -> (c, b) of  full = c (1 + b ep) Q + E
    ("VLL", "HV", "cross"): (16, -tau / 8),       # same-order VLL: 16 + tau n
    ("VLL", "NDR", "cross"): (16, sp.Rational(-1, 4)),   # BMU Greek: 16 - 4 ep
    ("SLR", "HV", "cross"): (4, -tau / 2),        # same-order SLR: 4 + tau n
    ("SLR", "NDR", "cross"): (4, sp.Integer(1)),  # BMU Greek: 4 (1 + ep)
    ("VLL", "HV", "same"): (4, 0), ("VLL", "NDR", "same"): (4, 0),
    ("SLR", "HV", "same"): (16, 0), ("SLR", "NDR", "same"): (16, 0),
}


def open_class(op, sch, sameE=False):
    """returns dict with x, r2 (on-shell rules), x0, r20 (p_s = 0 alone), checks.  sameE: same-line counterterm as the
    full d-dimensional string (subtracts the O(eps^2) part of the reduced coefficient) instead of coefficient-minimal."""
    col = sp.Rational(1, 2)
    Gi = gram().inv()
    p1, unit = unitp()
    Pq, _ = a0(open_pen_tree(op, "PV", sch), open_pen_tree(op, "PQ", sch))
    pq = coeffs(Pq, -1)
    tot, tot0, totC, trs = 0, 0, 0, 0
    corrE = 0
    csum = [0] * 5
    info = {}
    for t in OPEN_TYPES:
        kind, ss = OPEN_INFO[t]
        Ab, Bb = a0(open_bare(t, op, "PV", sch), open_bare(t, op, "PQ", sch))
        pi = sp.Matrix([open_bare(t, op, p, sch) for p in ("P1", "P2", "P3", "P4", "P5")])
        cvec = Gi * pi
        aphys = Ab - cvec[0] / 2 + cvec[3]
        Pf, _ = a0(open_pen_full(t, op, "PV", sch), open_pen_full(t, op, "PQ", sch))
        pf = coeffs(Pf, -1)
        c, b = EVAN[(op, sch, kind)]
        if kind == "cross" or sameE:
            AC = col * (-sp.Rational(ss, 4) / ep * (Pf - c * b * ep * Pq) + eta * ss / ep * Pq)
            kap = -sp.Rational(ss, 4) * col
            phiE = sp.expand(pf[0] - c * pq[0] - c * b * pq[-1])
            corrE += 2 * kap * phiE
        else:
            AC = col * (-sp.Rational(ss, 4) / ep * c * Pq + eta * ss / ep * Pq)
            phiE = None
        tot += col * aphys
        tot0 += col * Ab
        totC += AC
        trs += col * (Ab + Bb)
        for j in range(5):
            csum[j] += col * cvec[j]
        info[t] = dict(Ab=coeffs(Ab), cpoles=[coeffs(ci)[-1] for ci in cvec], AC=coeffs(AC),
                       ratio=sp.simplify(pf[-1] / (c * pq[-1])), phiE=phiE, pf=pf)
    R = sp.expand(tot + totC)
    R0 = sp.expand(tot0 + totC)
    cR = coeffs(R.subs(eta, 0))
    cR0 = coeffs(R0.subs(eta, 0))
    gauge = {k: sp.simplify(sp.diff(v, eta)) for k, v in coeffs(R).items()}
    dbl = sp.simplify(cR[-2] / p1)
    bareCT = sp.simplify(coeffs(sp.expand(tot).subs(eta, 0))[-2] / coeffs(sp.expand(totC).subs(eta, 0))[-2])
    x = sp.simplify((-4 * cR[-1] + corrE) / unit)
    x0 = sp.simplify((-4 * cR0[-1] + corrE) / unit)
    r2 = sp.simplify(cR[0] / unit)
    r20 = sp.simplify(cR0[0] / unit)
    return dict(x=x, x0=x0, r2=r2, r20=r20, dbl=dbl, bareCT=bareCT, gauge=gauge, trs=coeffs(trs),
                cs=[coeffs(c)[-1] for c in csum], csd=[coeffs(c)[-2] for c in csum], info=info, pq=pq,
                r1=sp.nsimplify(pq[0] / unit), cR=cR)


def open_section():
    pr("== open (non-closed) insertion into s -> d g*, two loops ==")
    res = {}
    for op in ("VLL", "SLR"):
        for sch in ("HV", "NDR"):
            for sameE in ((False, True) if sch == "HV" else (False,)):
                R = open_class(op, sch, sameE)
                res[(op, sch, sameE)] = R
                lab = "%s %s%s" % ({"VLL": "Q1", "SLR": "Qt5"}[op], sch, " (same-line CT = full string)" if sameE else "")
                pr("-- %s" % lab)
                for t in OPEN_TYPES:
                    I = R["info"][t]
                    pr("   %s (%s, s1s2 = %d): bare p_s=0 A = %s" % (t, OPEN_INFO[t][0], OPEN_INFO[t][1], I["Ab"]))
                    pr("        O(p_s) poles S1..S5: %s ; CT A_C = %s" % (I["cpoles"], I["AC"]))
                    pr("        Pen[full] pole / (c Pen[Q] pole) = %s ; Pen[full] = %s ; phi_E = %s" % (I["ratio"], I["pf"], I["phiE"]))
                pr("   checks: gauge (eta) dependence of renormalized class:", R["gauge"])
                pr("           summed bare transversality A+B (p_s = 0):", R["trs"])
                pr("           summed O(p_s) poles S1..S5:", R["cs"], " double:", R["csd"])
                pr("           double pole / p1 = %s (RG: 3/2) ; bare/CT double pole = %s (R-operation: -1/2)" % (R["dbl"], R["bareCT"]))
                pr("   renormalized class (Feynman gauge, minimal CT as stated):", R["cR"])
                pr("   gamma^(1)(-> P)/P-unit: x = %s   [p_s = 0 coefficient alone: x0 = %s]" % (sp.expand(R["x"]), sp.expand(R["x0"])))
                if sch == "HV":
                    pr("           tau = 2: x = %s ; tau = 0, 1: %s, %s" % (R["x"].subs(tau, 2), R["x"].subs(tau, 0), R["x"].subs(tau, 1)))
                pr("   finite part r2 (p_s = 0 Taylor coefficients, BJLW on-shell rules, q^2 = mu^2): %s = %s" % (sp.expand(R["r2"]), sp.N(R["r2"].subs(tau, 2))))
                pr("           [p_s = 0 coefficient alone: r20 = %s]" % sp.expand(R["r20"]))
                pr("   one-loop r^(1)(open %s-type -> P) in this scheme: %s" % ({"VLL": "Q2", "SLR": "Qt6"}[op], R["r1"]))
    import pickle
    pickle.dump({k: {kk: vv for kk, vv in v.items() if kk in ("x", "x0", "r2", "r20", "r1")} for k, v in res.items()},
                open(os.path.join(HERE, "fw", "open_res.pkl"), "wb"))
    # ---- scheme relations
    pr("== relations ==")
    xh, xn = res[("VLL", "HV", False)]["x"], res[("VLL", "NDR", False)]["x"]
    pr("  Q1: x_HV(tau) - x_NDR = %s ; BJLW [Delta r, gamma0]: Delta r_12(tau) gamma0_2P - gamma0_12 Delta r_2P = (tau+2)/2*2/3 + 6/3 = %s"
       % (sp.expand(xh - xn), sp.expand((tau + 2) / 3 + 2)))
    pr("  Q1: BJLW Table 5: x_HV(tau=2) = 1, x_NDR = -7/3 ; RG tau slope 1/3 (delta r_{Q1Q2} = 1/2 per tau, gamma0_2P = 2/3)")
    xh5, xn5 = res[("SLR", "HV", False)]["x"], res[("SLR", "NDR", False)]["x"]
    pr("  Qt5: x_HV(tau) = %s, x_NDR = %s ; BJLW Table 5 (f part of the Q5 row, eq. 5.11 Q5 = Qt5): HV 1/3 (tau = 2), NDR -11/3" % (xh5, xn5))
    for op, d12 in (("VLL", (tau + 2) / 2), ("SLR", 5 + tau / 2)):
        rh, rn = res[(op, "HV", False)]["r2"], res[(op, "NDR", False)]["r2"]
        r1n = res[(op, "NDR", False)]["r1"]
        D2 = sp.expand(rh - rn - d12 * r1n)
        rh0, rn0 = res[(op, "HV", False)]["r20"], res[(op, "NDR", False)]["r20"]
        D20 = sp.expand(rh0 - rn0 - d12 * r1n)
        pr("  %s: Delta r^(2)(->P)|class = r2_HV(tau) - r2_NDR - Delta r^(1)_{12}(tau) r^(1)_NDR(2->P),  Delta r_12 = %s, r^(1)_NDR = %s:"
           % ({"VLL": "Q1", "SLR": "Qt5"}[op], d12, r1n))
        pr("       on-shell rules: %s  (tau=2: %s = %s) ; p_s = 0 alone: %s (tau=2: %s)" % (D2, D2.subs(tau, 2), sp.N(D2.subs(tau, 2)), D20, D20.subs(tau, 2)))
    open(os.path.join(HERE, "main_open.out"), "w").write("\n".join(OUT) + "\n")


# ------------------------------------------------------------------ closed insertion (J13b class, V-A and V+A loop)
def closed_section():
    pr("== closed-loop insertion into s -> d g*, two loops (sA = 1: Qt1, J13b class; sA = -1: Q5 type) ==")
    col = sp.Rational(1, 2)
    Gi = gram().inv()
    p1, unit = unitp()
    Pq, _ = a0(cl_pen_tree("PV"), cl_pen_tree("PQ"))
    tot, tot0, totC = 0, 0, 0
    rows = {}
    for t in CL_TYPES:
        Ab, Bb = a0(cl_bare(*t, "PV"), cl_bare(*t, "PQ"))
        pi = sp.Matrix([cl_bare(*t, p) for p in ("P1", "P2", "P3", "P4", "P5")])
        cvec = Gi * pi
        Pf, _ = a0(cl_pen_full(*t, "PV"), cl_pen_full(*t, "PQ"))
        rows[t] = dict(Ab=Ab, cvec=cvec, Pf=Pf)
        pr("   type %s: bare p_s=0 A = %s" % (t, coeffs(Ab)))
        pr("        O(p_s) poles S1..S5: %s" % [coeffs(ci)[-1] for ci in cvec])
    for s_val, lab in ((1, "V-A loop (Qt1)"), (-1, "V+A loop (Q5 type)")):
        pq = coeffs(Pq.subs(sA, s_val), -1)
        tot, tot0, totC, corrE = 0, 0, 0, 0
        csum = [0] * 5
        for t in CL_TYPES:
            ss = CL_SIG[t]
            same = CL_SAME[t]
            if s_val == 1:
                c, b = (16, -tau / 8) if same else (4, -(2 - tau) / 2)
            else:
                c, b = (4, -tau / 2) if same else (16, -(2 - tau) / 8)
            Ab, cvec, Pf = rows[t]["Ab"].subs(sA, s_val), [x.subs(sA, s_val) for x in rows[t]["cvec"]], rows[t]["Pf"].subs(sA, s_val)
            pf = coeffs(Pf, -1)
            aphys = Ab - cvec[0] / 2 + cvec[3]
            AC = col * (-sp.Rational(ss, 4) / ep * (Pf - c * b * ep * Pq.subs(sA, s_val)) + eta * ss / ep * Pq.subs(sA, s_val))
            corrE += 2 * (-sp.Rational(ss, 4) * col) * sp.expand(pf[0] - c * pq[0] - c * b * pq[-1])
            tot += col * aphys
            tot0 += col * Ab
            totC += AC
            for j in range(5):
                csum[j] += col * cvec[j]
            pr("   %s type %s: c = %s, Pen[full] pole/(c Pen[Q] pole) = %s" % (lab, t, c, sp.simplify(pf[-1] / (c * pq[-1]))))
        R = sp.expand(tot + totC)
        cR = coeffs(R.subs(eta, 0))
        cR0 = coeffs(sp.expand(tot0 + totC).subs(eta, 0))
        x = sp.simplify((-4 * cR[-1] + corrE) / unit)
        x0 = sp.simplify((-4 * cR0[-1] + corrE) / unit)
        pr("-- %s:" % lab)
        pr("   gauge dependence:", {k: sp.simplify(sp.diff(v, eta)) for k, v in coeffs(R).items()})
        pr("   summed O(p_s) poles:", [coeffs(c)[-1] for c in csum], " double:", [coeffs(c)[-2] for c in csum])
        pr("   double pole / p1 = %s ; renormalized class: %s" % (sp.simplify(cR[-2] / p1), cR))
        pr("   x(tau) = %s (tau = 2: %s) ; x0(tau) = %s" % (sp.expand(x), x.subs(tau, 2), sp.expand(x0)))
        pr("   r2(tau) = %s (tau = 2: %s = %s) ; r20(tau) = %s" % (sp.expand(sp.simplify(cR[0] / unit)), sp.nsimplify(sp.simplify(cR[0] / unit).subs(tau, 2)),
                                                                  sp.N((cR[0] / unit).subs(tau, 2)), sp.expand(sp.simplify(cR0[0] / unit))))
    # Furry: vector part
    Rv = 0
    for t in CL_TYPES:
        ss = CL_SIG[t]
        Ab, cvec, Pf = rows[t]["Ab"], rows[t]["cvec"], rows[t]["Pf"]
        Rv += col * (Ab - cvec[0] / 2 + cvec[3]) + col * (-sp.Rational(ss, 4) / ep * Pf + eta * ss / ep * Pq)
    pr("   Furry: sA^0 part of bare + full-string CT:", coeffs(sp.expand(Rv).coeff(sA, 0)))
    pr("   J13b (calc/trackJ13b/penguin2l.out) V-A: x(tau) = (2 tau - 1)/3, r2 = 49/36 + 3 zeta3/2 - 5 tau/9, r20 = 28/9 - 5 tau/9")
    pr("   BJLW Table 5 HV f-part of the Q5 row: x = 1/3 (tau = 2), y = -6 C_F")
    open(os.path.join(HERE, "main_closed.out"), "w").write("\n".join(OUT) + "\n")


# ------------------------------------------------------------------ L x A
def la_section():
    pr("== two-gluon L x A class: coefficient of (sbar g^l P_L d)(qbar g_l g5 q) [and of (..)(qbar g_l q)] ==")
    pr("   colour C_F/2 per diagram; projection Tr_s[g_k P_R .] Tr_q[g5 g^k .] / 32 (axial), Tr_q[g^k .]/32 (vector)")
    pr("   expected: pole S = y/4 with y = +6 C_F (Q1, Qt1), -6 C_F (Q5, Qt5): S/C_F = +3/2, -3/2")
    CF = sp.Symbol("C_F")
    cases = [("Q1 open HV", lambda c, q: la_open(c, "VLL", q, "HV")), ("Q1 open NDR", lambda c, q: la_open(c, "VLL", q, "NDR")),
             ("Qt5 open HV", lambda c, q: la_open(c, "SLR", q, "HV")), ("Qt5 open NDR", lambda c, q: la_open(c, "SLR", q, "NDR")),
             ("Qt1 closed HV (sA=1)", lambda c, q: la_closed(c, q, "HV").subs(sA, 1)),
             ("Q5 closed HV (sA=-1)", lambda c, q: la_closed(c, q, "HV").subs(sA, -1))]
    for lab, fn in cases:
        for q in ("A", "V"):
            tot = sum(fn(c, q) for c in LA_TYPES) / 32 / 2    # colour C_F/2 -> per C_F
            cc = coeffs(tot)
            pr("  %s, %s: (per C_F) double pole %s, single pole %s (eta part %s), finite (IR-rearranged, not physical) %s"
               % (lab, q, cc[-2], sp.simplify(cc[-1].subs(eta, 0)), sp.simplify(sp.diff(cc[-1], eta)), sp.N(cc[0].subs(eta, 0))))
    if True:
        tot = sum(la_closed(c, "A", "HV") for c in LA_TYPES) / 64
        pr("  closed, axial projection, sA symbolic: single pole %s (must be odd in sA: Furry)" % sp.simplify(coeffs(tot)[-1].subs(eta, 0)))
    open(os.path.join(HERE, "main_la.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    sec = sys.argv[1] if len(sys.argv) > 1 else "all"
    if sec in ("one", "all"):
        one()
        open(os.path.join(HERE, "main_one.out"), "w").write("\n".join(OUT) + "\n")
    if sec in ("open", "all"):
        open_section()
    if sec in ("closed", "all"):
        closed_section()
    if sec in ("la", "all"):
        la_section()
