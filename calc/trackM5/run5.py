"""
Driver for gen5.py: run the FORM programs (cached in results/), evaluate the one-loop G functions,
restore the q-dimension of soft Forcer integrals, and return every piece as a sympy expression in
ep, pq, qq (Minkowski, p^2 = -1), Lq = ln(q_E^2) (p_E^2 = 1).

usage: python3 -I run5.py run <set>      set in {T, KIN, D}
"""
import json
import os
import sys
from functools import lru_cache
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gen5  # noqa: E402

ep, pq, qq, qt2, x, lam, Lq = sp.symbols('ep pq qq qt2 x lam Lq')
ORD = 3          # keep ep^k, k <= ORD - 1 ... truncation handled per use


def tagname(kind, seq, part, reg):
    return "%s_%s_%s_%s" % (kind, "".join(s[0] + (s[1] if len(s) > 1 else "") for s in seq), part, reg)


def run_piece(kind, seq, part, reg, NX=2):
    tag = tagname(kind, seq, part, reg)
    fn = os.path.join(gen5.RES, tag + ".json")
    if os.path.exists(fn):
        return json.load(open(fn))["P"]
    if reg == "H":
        L = 2 if "Pa" in seq else 1
        prog = gen5.prog_hard(seq, part, tag, NX, depth=2)
    elif reg == "S1":
        prog = gen5.prog_S1(seq, part, tag)
    elif reg == "S2":
        prog = gen5.prog_S2(seq, part, tag)
    if prog is None:
        res = "0"
    else:
        res = gen5.run_form(tag, prog, ["P"])["P"]
    json.dump({"seq": seq, "part": part, "reg": reg, "P": res}, open(fn, "w"))
    print(tag, "done", flush=True)
    return res


@lru_cache(None)
def Gser(a, b, n):
    """e^{ep gamma_E} G(a,b) (Euclidean, unit momentum), d = 4-2ep, through ep^n."""
    e = sp.Symbol('e')
    d2 = 2 - e
    if a <= 0 or b <= 0:
        return sp.Integer(0)
    ex = sp.gamma(a + b - d2)*sp.gamma(d2 - a)*sp.gamma(d2 - b)/(sp.gamma(a)*sp.gamma(b)*sp.gamma(2*d2 - a - b))
    ex = sp.gammasimp(ex*sp.exp(e*sp.EulerGamma))
    s = sp.series(ex, e, 0, n + 1).removeO()
    s = sp.expand(sp.expand_func(s))
    return s.subs(e, ep)


def evalS1(expr, n):
    """replace JH, JS by their series (through ep^n overall is the caller's job: use n+2 margin)."""
    JH, JS = sp.Function('JH'), sp.Function('JS')
    rep = {}
    for f in expr.atoms(sp.Function):
        if f.func == JH:
            a, b = int(f.args[0]), int(f.args[1])
            rep[f] = (-1)**(a + b)*Gser(a, b, n)
        elif f.func == JS:
            a, b = int(f.args[0]), int(f.args[1])
            rep[f] = (-1)**(a + b)*Gser(a, b, n)*(-qq)**(2 - a - b)*sp.exp(-ep*Lq)
    return expr.xreplace(rep)


def value(kind, seq, part, reg, n):
    """piece as expression (not yet truncated)."""
    rhs = run_piece(kind, seq, part, reg)
    if reg == "H":
        e = gen5.parse(rhs)
        return sp.expand(e.subs(qt2, qq + pq**2))
    if reg == "S1":
        e = gen5.parse(rhs, extra=("JH", "JS"))
        return evalS1(e, n)
    if reg == "S2":
        e = gen5.parse(rhs)
        e = sp.expand(e)
        out = 0
        for k in range(-40, 41, 2):
            c = e.coeff(lam, k)
            if c != 0:
                out += c*(-qq)**(sp.Rational(k, 2) + 4)*sp.exp(-2*ep*Lq)
        assert sp.expand(e - sum(e.coeff(lam, k)*lam**k for k in range(-40, 41, 2))) == 0
        return out


def trunc(expr, n):
    """Laurent series in ep through ep^n (Lq kept)."""
    s = sp.series(expr, ep, 0, n + 1).removeO()
    return sp.expand(s)


if __name__ == "__main__":
    which = sys.argv[2]
    if which in ("KT", "KD"):
        gen5.KRE = True
    if which == "KT":
        for s in gen5.orderings(1):
            for reg in ("H", "S1"):
                run_piece("KT", s, "F", reg)
    elif which == "KD":
        lo = int(sys.argv[3]) if len(sys.argv) > 3 else 0
        hi = int(sys.argv[4]) if len(sys.argv) > 4 else 11
        for i, s in enumerate(gen5.orderings(2)):
            if lo <= i <= hi:
                for part in ("F", "G"):
                    for reg in ("H", "S1", "S2"):
                        run_piece("KD", s, part, reg)
    if which == "T":
        for s in gen5.orderings(1):
            for reg in ("H", "S1"):
                run_piece("T", s, "F", reg)
    elif which == "KIN":
        for s in gen5.kin_orderings():
            for reg in ("H", "S1"):
                run_piece("KIN", s, "F", reg)
    elif which == "D":
        lo = int(sys.argv[3]) if len(sys.argv) > 3 else 0
        hi = int(sys.argv[4]) if len(sys.argv) > 4 else 11
        regs = sys.argv[5].split(",") if len(sys.argv) > 5 else ["H", "S1", "S2"]
        for i, s in enumerate(gen5.orderings(2)):
            if not lo <= i <= hi:
                continue
            for part in ("F", "G"):
                for reg in regs:
                    run_piece("D", s, part, reg)
