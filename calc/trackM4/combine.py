"""
Track M4 (b): combine the per-graph FORM/Forcer projections (vertex_form.py) into prescriptions.
Calibration: ONE number, x_pole of the two-loop vertex with the triangle read at leg 3 (= -3).
Kreimer slots are taken from kreimer_forests.kreimer_slots (forest structure of the full graph).
"""
import glob
import json
import os
import sys
from fractions import Fraction
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from kreimer_forests import kreimer_slots  # noqa: E402
from vertex_form import gram  # noqa: E402

ep = sp.Symbol("ep")
xi = sp.Symbol("xi")
Dd = sp.Symbol("D")
z3 = sp.zeta(3)


def load(L):
    data = []
    for f in sorted(glob.glob(os.path.join(HERE, "results", "L%d_*.json" % L))):
        d = json.load(open(f))
        d["proj"] = {pj: {int(s): sp.sympify(v, locals={"ep": ep}) for s, v in dd.items()}
                     for pj, dd in d["proj"].items()}
        data.append(d)
    return data


def pos(seq, v):
    return seq.index(v) + 1


def after(seq, v):
    return (2*pos(seq, v) - 1) % (2*len(seq))


def before(seq, v):
    return (2*pos(seq, v) - 2) % (2*len(seq))


def presc_slots(name, seq):
    """{slot: weight} for prescription `name` on ordering seq."""
    n = len(seq)
    if name.startswith("sym"):           # gamma5 at the vertex itself (external-vertex / Larin slot)
        v = "e" + name[3]
        return {after(seq, v): Fraction(1, 2), before(seq, v): Fraction(1, 2)}
    if name.startswith("bose_"):
        base = name[5:]
        out = {}
        for j in "123":
            for s, w in presc_slots(base + j, seq).items():
                out[s] = out.get(s, 0) + w/3
        return out
    if name.startswith("kint"):          # refM4 variant: Kreimer-type slots for an internal vertex
        a = name[4]
        o = "B" if a == "A" else "A"
        pa, po = pos(seq, a), pos(seq, o)
        nxt = lambda p, k: (p - 1 + k) % n + 1
        if nxt(pa, 2) == po and seq[nxt(pa, 1) - 1] in ("e1", "e2", "e3"):
            lo, hi = pa, po
        elif nxt(po, 2) == pa and seq[nxt(po, 1) - 1] in ("e1", "e2", "e3"):
            lo, hi = po, pa
        elif nxt(pa, 1) == po:
            lo, hi = pa, po
        elif nxt(po, 1) == pa:
            lo, hi = po, pa
        else:
            lo = hi = pa
        d = {(2*lo - 2) % (2*n): Fraction(1, 2)}
        s2 = (2*hi - 1) % (2*n)
        d[s2] = d.get(s2, 0) + Fraction(1, 2)
        return d
    if name in ("all5", "chiral78plain", "chiral78forest"):
        parts = {"all5": [("kre1", Fraction(1, 5)), ("kre2", Fraction(1, 5)), ("kre3", Fraction(1, 5)),
                          ("kintA", Fraction(1, 5)), ("kintB", Fraction(1, 5))],
                 "chiral78plain": [("kre1", Fraction(7, 24)), ("kre2", Fraction(7, 24)), ("kre3", Fraction(7, 24)),
                                   ("int", Fraction(1, 8))],
                 "chiral78forest": [("kre1", Fraction(7, 24)), ("kre2", Fraction(7, 24)), ("kre3", Fraction(7, 24)),
                                    ("kintA", Fraction(1, 16)), ("kintB", Fraction(1, 16))]}[name]
        out = {}
        for nm, w in parts:
            for sl, ww in presc_slots(nm, seq).items():
                out[sl] = out.get(sl, 0) + w*ww
        return out
    if name == "int":
        return {after(seq, "A"): Fraction(1, 4), before(seq, "A"): Fraction(1, 4),
                after(seq, "B"): Fraction(1, 4), before(seq, "B"): Fraction(1, 4)}
    v = "e" + name[-1]
    if n == 3:                            # one-loop triangle: no forests, i+ = i
        a = b = pos(seq, v)
    else:
        res, info, _, _ = kreimer_slots(seq, 0)
        a, b = info[v]["forest"]
    ip, iI = (2*a - 2) % (2*n), (2*b - 1) % (2*n)
    if name.startswith("kre"):            # Kreimer (i+ + iI)/2
        d = {ip: Fraction(1, 2)}
        d[iI] = d.get(iI, 0) + Fraction(1, 2)
        return d
    if name.startswith("kplus"):          # i+ only
        return {ip: Fraction(1)}
    if name.startswith("kI"):             # iI only
        return {iI: Fraction(1)}
    raise ValueError(name)


def project(data, name, part):
    P = {"P1": 0, "P2": 0}
    for d in data:
        if d["part"] != part:
            continue
        w = presc_slots(name, d["seq"])
        for pj in P:
            P[pj] += sum(sp.Rational(wt.numerator, wt.denominator)*d["proj"][pj][s] for s, wt in w.items())
    return P


M = gram()
Mm = sp.Matrix([[M["M11"], M["M12"]], [M["M12"], M["M22"]]]).subs(Dd, 4 - 2*ep)
Minv = sp.simplify(Mm.inv())


def xy(P):
    c = Minv*sp.Matrix([P["P1"], P["P2"]])
    return sp.expand(c[0]), sp.expand(c[1])


def ser(e, n=0):
    return sp.expand(sp.series(e, ep, 0, n + 1).removeO())


def coeffs(e, lo=-3, hi=0):
    s = ser(e, hi)
    return {k: sp.nsimplify(sp.simplify(s.coeff(ep, k)), [z3]) for k in range(lo, hi + 1)}


d1 = load(1)
x1, y1 = xy(project(d1, "sym3", "F"))
pole1 = ser(x1, 0).coeff(ep, -1)
C = sp.simplify(pole1/(-3))
print("calibration (two-loop vertex, triangle read at leg 3): raw x pole =", pole1, " -> C =", C)


def show(L, data, name, gauge=True):
    xf, yf = xy(project(data, name, "F"))
    xf, yf = xf/C, yf/C
    if gauge and L == 2:
        xg, yg = xy(project(data, name, "G"))
        xg, yg = xg/C, yg/C
    else:
        xg = yg = 0
    cx = coeffs(xf + (1 - xi)*xg, -3 if L == 2 else -2, 0)
    cy = coeffs(yf + (1 - xi)*yg, -3 if L == 2 else -2, 0)
    # x(p) = (-p^2)^{-(L+1) eps} X  ->  L-coefficient = -(L+1) Res X
    Lc = -(L + 1)*cx[-1]
    print("  %-34s x: 1/e^3 %s, 1/e^2 %s, 1/e %s, L %s, const %s ;  y: poles %s, const %s" % (
        name, cx.get(-3, 0), cx.get(-2, 0), cx[-1], Lc, sp.collect(sp.expand(cx[0]), [z3, xi]),
        [cy[k] for k in sorted(cy) if k < 0], sp.collect(sp.expand(cy[0]), [z3, xi])))
    return cx, cy


print("\nTWO-LOOP vertex Y^2 TrY^3 (outer loop over the one-loop triangle), Chen D-dim variant:")
for nm in ("sym3", "sym1", "sym2", "bose_sym"):
    show(1, d1, nm)
print("  [4D-eps reference (item2 kernel I_0(1) x K_1 = 4 + 8e): sym3 x = -3/e - 19/2, y = -4]")

d2 = load(2)
if d2:
    print("\nTHREE-LOOP vertex Y^2 TrY^5, Chen D-dim variant (%d graph files):" % len(d2))
    rows = ["sym3", "sym1", "sym2", "bose_sym", "kre3", "kre1", "kre2", "bose_kre",
            "kplus3", "kplus1", "kplus2", "bose_kplus", "kI3", "kI1", "kI2", "bose_kI", "int",
            "kintA", "kintB", "all5", "chiral78plain", "chiral78forest"]
    out = {}
    for nm in rows:
        out[nm] = show(2, d2, nm)
    print("\n4D-eps reference (calc/trackM3/item2_reading.out): external vertex -8/e, 24 L, 24z3-58, y -16;"
          " Bose vertex -8/(3e), 8L, 8z3-58/3, y -16/3; Kreimer leg 3 -2/e, 6L, 24z3-25+2xi, y -4;"
          " Kreimer Bose 0, 0, 16z3/3-34/9, y 0; internal 0")
    target = sp.Rational(16, 3)*z3 - sp.Rational(34, 9)
    print("Kreimer Bose-averaged x_const - (16 z3/3 - 34/9) =", sp.simplify(out["bose_kre"][0][0] - target))
