"""Referee J13b main: assemble the two-loop closed-loop penguin of Qt1 (HV), own code (gen.py, barw.py)."""
import os, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen
from gen import ep, eta, sA

I = sp.I
D = 4 - 2 * ep
OUT = []


def pr(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def ser(x, k=1):
    return sp.expand(sp.series(sp.expand(x), ep, 0, k).removeO())


def co(x, k):
    return sp.nsimplify(sp.simplify(ser(x, 2).coeff(ep, k)))


def poles(x):
    s = ser(x, 1)
    return {k: sp.simplify(s.coeff(ep, k)) for k in (-2, -1, 0)}


def AB(pv, pq):
    return (pv - pq) / 6, (4 * pq - pv) / 6


def gram():
    Z = sp.zeros(2)
    sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
    g = [sp.Matrix(sp.BlockMatrix([[Z, -I * s], [I * s, Z]])) for s in sig] + [sp.Matrix(sp.BlockMatrix([[Z, sp.eye(2)], [sp.eye(2), Z]]))]
    for a in range(4):
        for b in range(4):
            assert g[a] * g[b] + g[b] * g[a] == 2 * (1 if a == b else 0) * sp.eye(4)
    g5 = g[0] * g[1] * g[2] * g[3]
    PL, PR = (sp.eye(4) - g5) / 2, (sp.eye(4) + g5) / 2
    q = [0, 0, 0, 1]
    qs = sum((q[i] * g[i] for i in range(4)), sp.zeros(4))
    dl = lambda a, b: 1 if a == b else 0
    S = lambda j, a, r: [q[r] * g[a], q[a] * g[r], dl(a, r) * qs, qs * g[a] * g[r] - g[r] * g[a] * qs, q[a] * q[r] * qs][j]
    R = lambda j, a, r: [q[r] * g[a], q[a] * g[r], dl(a, r) * qs, g[a] * g[r] * qs - qs * g[r] * g[a], q[a] * q[r] * qs][j]
    G = sp.zeros(5)
    for i in range(5):
        for j in range(5):
            G[i, j] = sp.simplify(sum((R(i, a, r) * PR * S(j, a, r) * PL).trace() for a in range(4) for r in range(4)))
    return G


TYPES = [("d", "A"), ("d", "B"), ("s", "A"), ("s", "B")]
SGN = {("d", "A"): 1, ("d", "B"): -1, ("s", "A"): -1, ("s", "B"): 1}     # K_D = SGN/(4 ep) X(x)Y
CC = {("d", "A"): 4, ("d", "B"): 16, ("s", "A"): 16, ("s", "B"): 4}     # reversed / same order


def main():
    # ---------------- one loop
    o = gen.open1("HV")
    A1, _ = AB(-I * o["PV"], -I * o["PQ"])
    on = gen.open1("NDR")
    An = -I * (on["PV"] - on["PQ"]) / (2 * D - 2)
    p1 = co(A1, -1)
    pr("[1] open Q2 one loop, A coefficient: HV", ser(A1, 2), "| NDR", ser(An, 2))
    pr("    F_P: HV", sp.simplify(co(A1, 0) / p1), " NDR", sp.simplify(co(An, 0) / co(An, -1)),
       " NDR/HV =", sp.series(sp.simplify(An / A1), ep, 0, 3))
    t = gen.pen(gen.treeX, gen.treeY, "penQ")
    Aq, Bq = AB(I * t["PV"], I * t["PQ"])
    pr("    closed one loop of G_A(x)G_B:", ser(Aq, 2), " minus open (sA=1):", sp.simplify(ser(Aq.subs(sA, 1) - A1, 2)),
       " transverse A+B:", sp.simplify(ser(Aq + Bq, 2)))
    unit = -3 * p1
    pr("    p1 =", p1, " unit = -3 p1 =", unit, " r_HV(Q2) =", sp.simplify(co(A1, 0) / unit), " r_NDR(Q2) =",
       sp.simplify(co(An, 0) / unit), " Delta r =", sp.simplify((co(A1, 0) - co(An, 0)) / unit))
    # ---------------- two loops
    G = gram()
    pr("[2] Gram:", G.tolist())
    Gi = G.inv()
    col = sp.Rational(1, 2)
    R = 0; RB = 0; RC = 0; TR = 0; CS = [0] * 5
    rows = {}
    for tD in TYPES:
        b = gen.bare(*tD)
        A, B = AB(I * b["PV"], I * b["PQ"])
        t1 = sp.Matrix([I * b["R%d" % j] for j in range(1, 6)])
        c = Gi * t1
        aph = A - c[0] / 2 + c[3]
        X, Y = gen.ct_struct(*tD)
        pf = gen.pen(X, Y, "penF_%s%s" % tD)
        AF, BF = AB(I * pf["PV"], I * pf["PQ"])
        s = SGN[tD]
        CT = -s * AF / (4 * ep) + eta * s * Aq / ep
        rows[tD] = dict(A=A, B=B, c=c, AF=AF, CT=CT)
        RB += col * aph; RC += col * CT; TR += col * (A + B)
        for j in range(5):
            CS[j] += col * c[j]
        pr("  ", tD, "bare A (eta=0,sA=1):", poles(A.subs({eta: 0, sA: 1})))
        pr("      bare O(p) c_j poles (eta=0,sA=1):", [poles(cj.subs({eta: 0, sA: 1}))[-1] for cj in c])
        pr("      CT A:", poles(CT.subs({sA: 1})))
    R = sp.expand(RB + RC)
    RV = R.coeff(sA, 0); RA = R.coeff(sA, 1)
    pr("[3] vector part (Furry):", poles(RV))
    pr("    eta dependence of axial part:", {k: sp.expand(v).coeff(eta) for k, v in poles(RA).items()})
    cR = poles(RA.subs(eta, 0))
    pr("    renormalized axial class, d-dim CT:", cR, " finite =", sp.N(cR[0]))
    pr("    double pole / p1 =", sp.simplify(cR[-2] / p1))
    pr("    bare/CT double pole:", sp.simplify(poles(sp.expand(RB).subs(eta, 0).coeff(sA, 1))[-2] / poles(sp.expand(RC).subs(eta, 0).coeff(sA, 1))[-2]))
    pr("    summed transversality (bare, p=0):", poles(TR))
    pr("    summed O(p) c_j poles:", [poles(x)[-1] for x in CS], " double:", [poles(x)[-2] for x in CS])
    pr("    summed O(p) c_j finite (eta=0,sA=1):", [poles(x.subs({eta: 0, sA: 1}))[0] for x in CS])
    pr("    bare p=0 A summed finite (eta=0, sA=1):", poles(sum(col * rows[t]["A"] for t in TYPES).subs({eta: 0, sA: 1})))
    # ---------------- evanescent bookkeeping
    b16, b4, tau = sp.symbols("b16 b4 tau")
    pq = poles(Aq.subs(sA, 1))
    shift_pole = 0; shift_fin = 0; corrE = 0
    for tD in TYPES:
        s = SGN[tD]; c = CC[tD]; bb = b16 if c == 16 else b4
        pf = poles(rows[tD]["AF"].subs(sA, 1))
        pr("   ", tD, "pole(pen full)/(c pole(pen Q)) =", sp.simplify(pf[-1] / (c * pq[-1])))
        # MS-bar CT = d-dim CT + col*s*c*b/4 * pen(Q)
        shift_pole += col * s * c * bb / 4 * pq[-1]
        shift_fin += col * s * c * bb / 4 * pq[0]
        phiE = pf[0] - c * pq[0] - c * bb * pq[-1]
        zQE = -s * col / 4                 # coefficient of E/ep in the CT
        corrE += -2 * zQE * (-phiE)         # -2 Z^(1,1)_QE Z^(1,0)_EP * unit, Z^(1,0)_EP*unit = -phiE
    b2 = cR[-1] + shift_pole
    gam1 = sp.expand((-4 * b2 + corrE) / unit)
    sub = {b16: -tau / 8, b4: -(2 - tau) / 2}
    pr("[4] gamma1(Qt1->P)/P-unit (b16, b4):", gam1, " ; HV(tau):", sp.simplify(gam1.subs(sub)),
       " tau=2:", sp.simplify(gam1.subs(sub).subs(tau, 2)))
    pr("    without E bookkeeping (d-dim CT only):", sp.simplify(-4 * cR[-1] / unit))
    r2 = sp.simplify(((cR[0] + shift_fin) / unit).subs(sub))
    pr("[5] r2_HV(tau)(Qt1)|_P =", sp.expand(r2), " tau=2:", sp.nsimplify(sp.expand(r2.subs(tau, 2))), "=", sp.N(r2.subs(tau, 2)))
    # variants: no on-shell projection (A only) and gauge choices
    RAa = sp.expand(sum(col * (rows[t]["A"] + rows[t]["CT"]) for t in TYPES)).coeff(sA, 1).subs(eta, 0)
    pa = poles(RAa)
    pr("    variant: p_s=0 A only (no on-shell projection): poles", pa, " gamma1 =",
       sp.simplify(((-4 * (pa[-1] + shift_pole) + corrE) / unit).subs(sub)),
       " r2 =", sp.expand(sp.simplify(((pa[0] + shift_fin) / unit).subs(sub))))
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "main.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
