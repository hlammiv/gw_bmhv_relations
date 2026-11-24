"""
Assemble Track M5: Ktil(q) = N1 * P / G for every row, region by region, order by order in q.
N1 fixed once: one-loop hard region at q^0, ep^0 gives Ktil = 4/3 (Track M's k_1).
Everything else is a test: Track M's q = 0 rows (4/3 + 26/9 ep; kinetic -4 - 10 ep; two-loop 8/3, 2/3)
and Ktil(q) = const (local breaking).

Output per row: Ktil split into  hard x^0, hard x^1, hard x^2, S1, S2  and the total, as functions of
pq = p.q, qq = q^2 (Minkowski, p^2 = -1) and Lq = ln(q_E^2/p_E^2).
"""
import os
import sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gen5  # noqa: E402
import run5  # noqa: E402

ep, pq, qq, x, Lq, xi = sp.symbols('ep pq qq x Lq xi')
z3 = sp.zeta(3)


def ser(e, n):
    e = sp.expand(e)
    s = sp.series(e, ep, 0, n + 1).removeO()
    return sp.expand(s)


def piece(kind, seqs, part, n):
    """dict region/order -> Ktil contribution (through ep^n)."""
    out = {}
    for reg in ("H", "S1", "S2"):
        tot = 0
        for s in seqs:
            if reg == "S2" and kind != "D":
                continue
            v = run5.value(kind, s, part, reg, n + 3)
            tot += v
        K = sp.expand(tot)/(4*(qq + pq**2))       # Ktil = -N1 P/qt2 with N1 = -1/4
        if reg == "H":
            K = sp.expand(sp.expand(tot))
            for k in range(3):
                out["H%d" % k] = ser(sp.expand(K.coeff(x, k))/(4*(qq + pq**2)), n)
        else:
            out[reg] = ser(K, n)
    out["tot"] = sp.expand(sum(out.values()))
    return out


def show(name, d, n):
    print("==", name)
    for k, v in d.items():
        for j in range(-2, n + 1):
            c = sp.factor(sp.simplify(v.coeff(ep, j)))
            if c != 0:
                print("   %-4s ep^%d: %s" % (k, j, c))


if __name__ == "__main__":
    which = sys.argv[1:] or ["T", "KIN", "D"]
    res = {}
    if "T" in which or "KIN" in which or "D" in which:
        T = piece("T", gen5.orderings(1), "F", 1)
        show("one-loop triangle T", T, 1)
        KIN = piece("KIN", gen5.kin_orderings(), "F", 1)
        show("kinetic insertions, unit coefficient, sum over lines", KIN, 1)
        sct = {k: ser(-xi/ep*(3*T[k] + KIN[k]), 0) for k in T}
        fct = {k: ser((5 + xi)/6*KIN[k], 0) for k in T}
        show("singular counterterms (-xi/ep)(3 vertex + kinetic)", sct, 0)
        show("finite counterterm (5+xi)/6 kinetic", fct, 0)
    if "D" in which:
        DF = piece("D", gen5.orderings(2), "F", 0)
        show("two-loop diagrams, Feynman part", DF, 0)
        DG = piece("D", gen5.orderings(2), "G", 0)
        show("two-loop diagrams, coefficient of (1-xi)", DG, 0)
        keys = DF.keys()
        tot = {k: sp.expand(DF[k] + (1 - xi)*DG[k] + sct.get(k, 0) + fct.get(k, 0)) for k in keys}
        show("TOTAL k2 = diagrams + singular + finite counterterms", tot, 0)
        nofct = {k: sp.expand(DF[k] + (1 - xi)*DG[k] + sct.get(k, 0)) for k in keys}
        show("diagrams + singular counterterms (no finite counterterm)", nofct, 0)
