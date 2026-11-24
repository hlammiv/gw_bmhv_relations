"""Region-wise poles of P (before division by G; the division in assemble*.py hides 1/ep terms from
sympy's coeff because the denominator ep*(qq+pq^2) is expanded).  Ktil pole = N*pole(P)/G."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, gen5, run5
ep, qq, pq, x = sp.symbols('ep qq pq x')
def pole(e):
    s = sp.expand(sp.series(sp.expand(e), ep, 0, 0).removeO())
    return sp.factor(sp.expand(s*ep).subs(ep, 0)) if s != 0 else 0
print("BMHV (Ktil units, N1 = -1/4):")
for kind, seqs, parts, regs in (("T", gen5.orderings(1), "F", ("H", "S1")),
                                ("KIN", gen5.kin_orderings(), "F", ("H", "S1")),
                                ("D", gen5.orderings(2), "FG", ("H", "S1", "S2"))):
    for part in parts:
        for reg in regs:
            tot = sum(run5.value(kind, s, part, reg, 3) for s in seqs)
            tot = sp.expand(tot)
            if reg == "H":
                for k in range(3):
                    print(" ", kind, part, "H%d" % k, sp.factor(pole(tot.coeff(x, k))/(4*(qq + pq**2))))
            else:
                print(" ", kind, part, reg, sp.factor(pole(tot)/(4*(qq + pq**2))))
gen5.KRE = True; gen5.LOC["i_"] = sp.I
NK = -sp.I/2
print("Kreimer, reading E2 (Ktil units, before the (1-ep)(1-2ep) division):")
for part in "FG":
    for reg in ("H", "S1", "S2"):
        acc = 0
        for s in gen5.orderings(2):
            v = sp.expand(run5.value("KD", s, part, reg, 3))
            acc += sum(w*v.coeff(sp.Symbol("SL%d" % k)) for k, w in gen5.kslots(s)["E2"].items())
        acc = sp.expand(acc)
        if reg == "H":
            acc = acc.coeff(x, 2)
        print(" ", part, reg, sp.factor(NK*pole(acc)/(-(qq + pq**2))))
