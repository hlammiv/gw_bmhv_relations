"""Referee J13e main: open two-loop Q1 insertion into s -> d g* in HV(tau), own engine gen.py.
Usage: python3 -I main.py [closed]   (closed = engine validation against the closed Qt1 class)."""
import os, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen
from gen import ep, eta, B, I as Ix, PL, PR

I = sp.I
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
    # Tr[g_a (A g^a + B Qs Q^a) P_L] summed: pv = 2(4A + B) ... same linear map as the earlier referee code
    return (pv - pq) / 6, (4 * pq - pv) / 6


TYPES = [("d", "A"), ("d", "B"), ("s", "A"), ("s", "B")]
SGN = {("d", "A"): 1, ("d", "B"): -1, ("s", "A"): -1, ("s", "B"): 1}


def ct_XY(mode, side, orient, g1, g2):
    """collapsed vertex structures (X first vertex string, Y second), d-dim labels ro, nu."""
    if mode == "open":
        same = (side, orient) in (("d", "A"), ("s", "B"))
        if side == "d" and orient == "A":
            return g1, [Ix("nu"), Ix("ro")] + g2 + [Ix("ro"), Ix("nu")], "same"
        if side == "s" and orient == "B":
            return [Ix("nu"), Ix("ro")] + g1 + [Ix("ro"), Ix("nu")], g2, "same"
        if side == "d":   # dB
            return g1 + [Ix("ro"), Ix("nu")], g2 + [Ix("ro"), Ix("nu")], "cross_same_order"
        return [Ix("nu"), Ix("ro")] + g1, [Ix("nu"), Ix("ro")] + g2, "cross_same_order"   # sA
    # closed (s d)(u u): X on the open line, Y in the loop trace before the chain
    X = (g1 + [Ix("ro"), Ix("nu")]) if side == "d" else ([Ix("nu"), Ix("ro")] + g1)
    Y = ([Ix("nu"), Ix("ro")] + g2) if orient == "A" else (g2 + [Ix("ro"), Ix("nu")])
    kind = "cross_same_order" if (side, orient) in (("d", "B"), ("s", "A")) else "cross_reversed"
    return X, Y, kind


def run_class(mode, g2=None, label="", g1=None, norm=1, csame=4, ccross=16, bcross=None):
    ph = (-I if mode == "open" else I) * norm
    g1 = g1 or gen.GA
    g2t = g2 or gen.GA
    # one-loop tree-structure penguin (same topology class)
    t = gen.pen(mode, g1, g2t, [], "tree" + label)
    Aq, Bq = AB(ph * t["PV"], ph * t["PQ"])
    to = gen.pen("open", gen.GA, gen.GA, [], "treeQ2")
    A1, _ = AB(-I * to["PV"], -I * to["PQ"])
    p1 = co(A1, -1)
    unit = -3 * p1
    pr("== %s %s: one-loop tree-structure penguin A =" % (mode, label), ser(Aq, 2), "; transverse:", sp.simplify(ser(Aq + Bq, 2)))
    pr("   open Q2 one loop A1 =", ser(A1, 2), " F_P(HV) = 1 +", sp.simplify(co(A1, 0) / p1), "ep ; p1 =", p1, "unit =", unit)
    G = gen.gram()
    pr("   Gram (FORM):", G.tolist())
    Gi = G.inv()
    col = sp.Rational(1, 2)
    RB = 0; RC = 0; TR = 0; CS = [0] * 5
    rows = {}
    for tD in TYPES:
        b = gen.bare(mode, *tD, gB=g2, gA=(None if g1 is gen.GA else g1), tagx=label)
        A, Bc = AB(ph * b["PV"], ph * b["PQ"])
        t1 = sp.Matrix([ph * b["R%d" % j] for j in range(1, 6)])
        c = Gi * t1
        aph = A - c[0] / 2 + c[3]
        X, Y, kind = ct_XY(mode, *tD, g1, g2t)
        pf = gen.pen(mode, X, Y, ["nu", "ro"], "F_%s%s%s" % (tD[0], tD[1], label))
        AF, _ = AB(ph * pf["PV"], ph * pf["PQ"])
        s = SGN[tD]
        CT = -s * AF / (4 * ep) + eta * s * Aq / ep
        rows[tD] = dict(A=A, c=c, AF=AF, CT=CT, kind=kind)
        RB += col * aph; RC += col * CT; TR += col * (A + Bc)
        for j in range(5):
            CS[j] += col * c[j]
        pr("  ", tD, kind, "bare A p=0:", poles(A))
        pr("      bare O(p) c_j poles:", [poles(cj)[-1] for cj in c])
        pr("      d-dim CT A:", poles(CT))
    R = sp.expand(RB + RC)
    pr("   eta dependence (renormalized, d-dim CT):", {k: sp.expand(v).coeff(eta) for k, v in poles(R).items()})
    cR = poles(R.subs(eta, 0))
    pr("   renormalized class (d-dim CT):", cR)
    pr("   double pole / p1 =", sp.simplify(cR[-2] / p1), " bare/CT double:",
       sp.simplify(poles(sp.expand(RB).subs(eta, 0))[-2] / poles(sp.expand(RC).subs(eta, 0))[-2]))
    pr("   summed transversality (bare p=0):", poles(TR))
    pr("   summed O(p) c_j poles:", [poles(x)[-1] for x in CS], " double:", [poles(x)[-2] for x in CS])
    # evanescent bookkeeping
    tau, b16, b4 = sp.symbols("tau b16 b4")
    pq = poles(Aq)
    shift_pole = 0; shift_fin = 0; corrE = 0; shift_fin_full = 0
    for tD in TYPES:
        s = SGN[tD]; kind = rows[tD]["kind"]
        pfp = poles(rows[tD]["AF"])
        if kind == "same":
            c, bb = csame, 0
        elif kind == "cross_same_order":
            c, bb = ccross, (b16 if bcross is None else bcross(tau))
        else:
            c, bb = 4, b4
        pr("   ", tD, kind, "pole(Pen full)/(c pole(Pen Q)) =", sp.simplify(pfp[-1] / (c * pq[-1])))
        phiE = sp.simplify(pfp[0] - c * pq[0] - c * bb * pq[-1])
        if kind == "same":
            pr("       same-line: finite(Pen full) - 4 finite(Pen Q) =", phiE, " (=phi_E; minimal CT subtracts 4Q/ep only)")
            # minimal CT = d-dim CT + s*(Pen full - 4 Pen Q)/(4 ep)  (adds back the O(ep) part of the full string)
            dpen = sp.expand(rows[tD]["AF"] - csame * Aq)
            shift_fin += col * s * poles(dpen / (4 * ep))[0]
            shift_pole += col * s * poles(dpen / (4 * ep))[-1]
            continue
        shift_pole += col * s * c * bb / 4 * pq[-1]
        shift_fin += col * s * c * bb / 4 * pq[0]
        shift_fin_full += col * s * c * bb / 4 * pq[0]
        zQE = -s * col / 4
        corrE += -2 * zQE * (-phiE)
    sub = {b16: -tau / 8, b4: -(2 - tau) / 2}
    for nmv, sp_ in (("minimal same-line CT", shift_pole), ):
        b2 = cR[-1] + sp_
        gam1 = sp.expand(((-4 * b2 + corrE) / unit).subs(sub))
        pr("   gamma1(->P)/P-unit [%s]: x =" % nmv, sp.simplify(gam1), " tau=2:", sp.simplify(gam1.subs(tau, 2)))
    r2 = sp.expand(sp.simplify(((cR[0] + shift_fin) / unit).subs(sub)))
    r2f = sp.expand(sp.simplify(((cR[0] + shift_fin_full) / unit).subs(sub)))
    pr("   r2 (on-shell rules, q^2=mu^2), minimal same-line CT:", r2, " tau=2:", sp.nsimplify(r2.subs(tau, 2)), "=", sp.N(r2.subs(tau, 2)))
    pr("   r2, same-line CT = full d-dim string:", r2f, " difference:", sp.simplify(r2f - r2))
    # p_s = 0 coefficient alone
    RAa = sp.expand(sum(col * (rows[t]["A"] + rows[t]["CT"]) for t in TYPES)).subs(eta, 0)
    pa = poles(RAa)
    pr("   variant p_s=0 A only: x0 =", sp.simplify(((-4 * (pa[-1] + shift_pole) + corrE) / unit).subs(sub)),
       " r2_0 =", sp.expand(sp.simplify(((pa[0] + shift_fin) / unit).subs(sub))))
    return dict(x=gam1, r2=r2, r2f=r2f)


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "open"
    if which == "closed":
        run_class("closed")
    elif which == "open":
        run_class("open")
    elif which == "open5":
        # Qt5 = -2 (sbar P_R u)(ubar P_L d): same-line c = 16 exact, cross same-order SLR c = 4, b = -tau/2
        run_class("open", g2=[PL], g1=[PR], norm=-2, csame=16, ccross=4, bcross=lambda t: -t / 2, label="Qt5")
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "main_%s.out" % which), "w").write("\n".join(OUT) + "\n")
