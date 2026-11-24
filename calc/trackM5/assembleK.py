"""
Track M5, task 3: the two-loop three-photon function in Kreimer's final reading prescription
(anticommuting gamma5, slots of gen5.kslots = trackM's "outside" rule, Chen's D-dimensional eps), at
q != 0 in the same small-q expansion (regions H, S1, S2).  Symmetric MS-bar counterterms cancel
identically in the closed loop (3 dZ1 - 3 dZ2 = 0 at any q), so the blob is the two-loop graphs alone.

Normalization: Ktil = NK * P / (G (1-ep)(1-2ep)), the last factor being the D-dimensional
eps.eps contraction relative to four dimensions; NK fixed once by the one-loop reading at the q leg
(E2) at q^0, ep^0: Ktil = 4 (covariant value).  Tests: one loop read at E1, E3: 0 (vector WI) at all q;
two loops at q^0: 4 (E2 = the q leg), -2, -2 (trackM.tex table, "outside" rows); Bose average 0.
"""
import os
import sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gen5  # noqa: E402
import run5  # noqa: E402

ep, pq, qq, x, Lq, xi = sp.symbols('ep pq qq x Lq xi')
gen5.KRE = True
gen5.LOC["i_"] = sp.I


def ser(e, n):
    return sp.expand(sp.series(sp.expand(e), ep, 0, n + 1).removeO())


def piece(kind, seqs, part, n):
    out = {r: {} for r in ("E1", "E2", "E3")}
    regs = ("H", "S1", "S2") if kind == "KD" else ("H", "S1")
    for reg in regs:
        acc = {r: 0 for r in out}
        for s in seqs:
            v = sp.expand(run5.value(kind, s, part, reg, n + 3))
            sl = gen5.kslots(s)
            for r in out:
                acc[r] += sum(w*v.coeff(sp.Symbol("SL%d" % k)) for k, w in sl[r].items())
        for r in out:
            tot = sp.expand(acc[r])
            if reg == "H":
                for k in range(3):
                    out[r]["H%d" % k] = tot.coeff(x, k)
            else:
                out[r][reg] = tot
    return out


def norm(d, NK, n):
    res = {}
    for r, dd in d.items():
        res[r] = {}
        for k, v in dd.items():
            res[r][k] = ser(NK*v/((-(qq + pq**2))*(1 - ep)*(1 - 2*ep)), n)
        res[r]["tot"] = sp.expand(sum(res[r].values()))
    res["Bose"] = {k: sp.expand(sum(res[r][k] for r in ("E1", "E2", "E3"))/3) for k in res["E1"]}
    return res


def show(name, d, n):
    print("==", name)
    for r, dd in d.items():
        for k, v in dd.items():
            for j in range(-2, n + 1):
                c = sp.factor(sp.simplify(v.coeff(ep, j)))
                if c != 0:
                    print("   read %-4s %-4s ep^%d: %s" % (r, k, j, c))


if __name__ == "__main__":
    T = piece("KT", gen5.orderings(1), "F", 1)
    h0 = sp.expand(T["E2"]["H0"])
    c0 = sp.limit(sp.expand(h0/(-(qq + pq**2))), ep, 0)
    NK = sp.Rational(4)/c0
    print("NK =", NK)
    show("one loop, Kreimer reading", norm(T, NK, 1), 1)
    DF = norm(piece("KD", gen5.orderings(2), "F", 0), NK, 0)
    show("two-loop graphs, Feynman part", DF, 0)
    DG = norm(piece("KD", gen5.orderings(2), "G", 0), NK, 0)
    show("two-loop graphs, coefficient of (1-xi)", DG, 0)
