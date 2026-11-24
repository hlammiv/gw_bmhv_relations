"""SC2/F6: copy of calc/refM5/assemble_mine.py reading two_loop_xi pieces (SC2_PART = F or G).
refM5: assemble the referee's own region pieces (two_loop.py), Euclidean:
a = p.q, b^2 = q_perp^2, s^2 = q^2 = a^2 + b^2, Lq = ln s^2 (p^2 = 1).
Ktil = C * P / b^2 with C from the one-loop H region at q^0, ep^0 (Ktil = 4/3).
Worker's table is Minkowski (pq = -a, qq = -s^2): their 'c*qq' is '-c*s^2' here."""
import json
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # SC2: own directory (python -I)
import sympy as sp
import two_loop_xi as T

ep, a, b, s, s2, x, lam, Lq = sp.symbols('ep a b s s2 x lam Lq')
z2, z3 = sp.Symbol('z2'), sp.Symbol('z3')
GH, GS = sp.Function('GH'), sp.Function('GS')


def Gser(n1, n2, N):
    e = sp.Symbol('e')
    h = 2 - e
    ex = sp.gamma(n1 + n2 - h)*sp.gamma(h - n1)*sp.gamma(h - n2)/(sp.gamma(n1)*sp.gamma(n2)*sp.gamma(2*h - n1 - n2))
    ex = ex*sp.exp(e*sp.EulerGamma)
    return sp.expand(sp.series(ex, e, 0, N + 1).removeO().subs(e, ep))


def load(kind, seq, reg):
    tag = "%s_%s_%s" % (kind, "".join(v[0] + v[1] for v in seq), reg)
    txt = json.load(open(os.path.join(T.WORK, tag + ".json")))["P"].replace("^", "**")
    return sp.sympify(txt, locals={"rat": lambda u, v: u/v, "GH": GH, "GS": GS, "ep": ep, "a": a, "b": b,
                                   "s": s, "s2": s2, "x": x, "lam": lam, "z2": z2, "z3": z3})


def region_value(kind, seq, reg, N):
    e = load(kind, seq, reg)
    if reg == "H":
        return sp.expand(e)
    if reg == "S1":
        rep = {}
        for f in e.atoms(GH):
            rep[f] = Gser(int(f.args[0]), int(f.args[1]), N)
        for f in e.atoms(GS):
            n1, n2 = int(f.args[0]), int(f.args[1])
            rep[f] = Gser(n1, n2, N)*s2**(2 - n1 - n2)*sp.exp(-ep*Lq)
        return e.xreplace(rep)
    if reg == "S2":
        e = sp.expand(e)
        out = 0
        for k in range(-30, 31):
            c = e.coeff(lam, k)
            if c != 0:
                out += c*s**(k + 8)*sp.exp(-2*ep*Lq)
        return out


def ser(e, N):
    e = e.subs(s2, a**2 + b**2).subs(s, sp.sqrt(a**2 + b**2))
    r = sp.series(e, ep, 0, N + 1).removeO()
    return sp.expand(sp.simplify(sp.expand(r)))


def assemble(kind, L, N, C):
    seqs = T.orderings(L)
    out = {}
    regs = ["H", "S1"] + (["S2"] if L == 2 else [])
    for reg in regs:
        tot = sum(region_value(kind, sq, reg, N + 3) for sq in seqs)
        if reg == "H":
            tot = sp.expand(tot)
            for kx in range(3):
                out["H%d" % kx] = ser(C*tot.coeff(x, kx + 2)/b**2, N)
        else:
            out[reg] = ser(C*tot/b**2, N)
    out["tot"] = sp.expand(sum(out.values()))
    return out


def show(name, d, N):
    print("==", name)
    for k, v in d.items():
        for j in range(-2, N + 1):
            c = sp.factor(sp.simplify(sp.expand(v).coeff(ep, j)))
            if c != 0:
                print("   %-4s ep^%d: %s" % (k, j, c))


if __name__ == "__main__":
    H0 = sp.expand(sum(region_value("T", sq, "H", 3) for sq in T.orderings(1)))
    c0 = sp.series(H0.coeff(x, 2)/b**2, ep, 0, 1).removeO().coeff(ep, 0)
    C = sp.Rational(4, 3)/c0
    print("C (one loop) =", C)
    show("one-loop triangle (own pipeline)", assemble("T", 1, 1, C), 1)
    if "D" in sys.argv[1:]:
        DX = assemble("D", 2, 0, C)
        show("two-loop graphs, part %s (own normalization C from one loop)" % T.PART, DX, 0)
        if T.PART == "G":
            # Euclidean propagator [delta - (1-xi) kk/k^2]/k^2: coefficient of (1-xi) is -G
            show("coefficient of (1-xi) = -G  (Track M5 table: H0 2/3, H2 -13/24 qq, S1 -1/9 qq, S2 47/72 qq; qq = -s^2)",
                 {k: sp.expand(-v) for k, v in DX.items()}, 0)
