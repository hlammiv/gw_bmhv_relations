"""
Referee J13b: literature relations, transcribed by parsing the TeX source of BJLW (hep-ph/9211304) directly
(Table 5 and Appendix A), not from the worker's transcription.

Checks
 [1] BJLW Eq. (2.12):  gamma1_HV - gamma1_NDR = [Delta r, gamma0] + 2 beta0 Delta r   on Q1..Q6,
     Delta r = r_HV - r_NDR from Eqs. (3.8), (3.9), (3.12), (3.12a), (3.13).
 [2] Eq. (5.7)-(5.10) with Delta~r_NDR (Eq. (3.16)).
 [3] decomposition of the Q1 row into x P + y (1,0,-1,0).
 [4] GH NNLO change-of-scheme formula from Z0 = F Za with random numeric matrices.
Usage: python3 -I lit_check.py <path to 9211304.tex>   (the paper is read as data only)
"""
import re, sys
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations, implicit_multiplication_application

N, f = sp.symbols("N f")
TR = standard_transformations + (implicit_multiplication_application,)


def tex2py(s):
    s = s.replace("\n", " ").replace("\\left", "").replace("\\right", "").replace("\\", " \\").replace("$", "")
    s = s.replace(" \\over", "\\over")
    # brace tree -> fractions
    def grp(i):
        out = []
        while i < len(s):
            ch = s[i]
            if ch == "{":
                sub, i = grp(i + 1)
                out.append("(" + sub + ")")
            elif ch == "}":
                break
            else:
                out.append(ch)
            i += 1
        txt = "".join(out)
        if "\\over" in txt:
            a, b = txt.split("\\over", 1)
            txt = "(" + a + ")/(" + b + ")"
        return txt, i
    t, _ = grp(0)
    t = t.replace("^", "**").replace(" ", "")
    return t


def P(s):
    return sp.simplify(parse_expr(tex2py(s), local_dict={"N": N, "f": f}, transformations=TR))


def table5(src):
    i0 = src.index("label{tab:5}")
    seg = src[i0:src.index("\\end{tabular}", i0)]
    seg = re.sub(r"\\\s*\n\s*", " ", seg)        # FORM-like line continuations "\ <newline>"
    seg = seg.replace("\\tvs", " ")
    g = {"NDR": sp.zeros(6), "HV": sp.zeros(6)}
    for m in re.finditer(r"\$\((\d),(\d)\)\$\s*&\s*\$(.*?)\$\s*&\s*\$(.*?)\$", seg, re.S):
        i, j = int(m.group(1)) - 1, int(m.group(2)) - 1
        g["NDR"][i, j] = P(m.group(3))
        g["HV"][i, j] = P(m.group(4))
    return g


def gamma0(src):
    i0 = src.index("One--Loop Anomalous Dimension Matrix")
    seg = src[src.index("\\begin{array}", i0):src.index("\\end{array}", i0)]
    seg = seg.split("}", 2)[2]
    seg = re.sub(r"\\\s*\n\s*", " ", seg).replace("\\svs", "")
    rows = [r for r in seg.split("\\\\") if r.strip()]
    M = sp.zeros(6)
    for i in range(6):
        ent = rows[i].split("&")
        for j in range(6):
            M[i, j] = P(ent[j]).subs({sp.Symbol("u"): 0, sp.Symbol("d"): 0})
    return M


def main(path):
    src = open(path, encoding="latin-1").read()
    g = table5(src)
    g0 = gamma0(src)
    print("gamma0 (Q1..Q6) parsed:", g0.tolist())
    print("Table 5 HV row 1:", list(g["HV"][0, :]), "\nTable 5 NDR row 1:", list(g["NDR"][0, :]))
    Pv = sp.Matrix([[0, 0, -1 / N, 1, -1 / N, 1]])
    dr = sp.zeros(6)
    cc = sp.Matrix([[2 * N - 4 / N, 2], [2, 2 * N - 4 / N]])
    lr = sp.Matrix([[2 * N - 8 / N, 6], [4, 4 * N - 8 / N]])
    dr[0:2, 0:2] = cc; dr[2:4, 2:4] = cc; dr[4:6, 4:6] = lr
    dr[1, :] += -sp.Rational(1, 3) * Pv
    dr[2, :] += -sp.Rational(2, 3) * Pv
    beta0 = (11 * N - 2 * f) / 3
    res = sp.simplify(g["HV"] - g["NDR"] - (dr * g0 - g0 * dr) - 2 * beta0 * dr)
    print("[1] Eq. (2.12) residual (HV - NDR - [dr,g0] - 2 b0 dr), b = HV, a = NDR:", res.tolist())
    res2 = sp.simplify(g["NDR"] - g["HV"] - (dr * g0 - g0 * dr) - 2 * beta0 * dr)
    print("    (control: wrong-sign residual is nonzero:", res2 != sp.zeros(6), ")")
    # [2] Eq. (5.7): Delta~r_NDR (3.16): read it
    i0 = src.index("label{eq:3.16}") if "label{eq:3.16}" in src else -1
    print("[2] Eq. (3.16) source:", src[src.rfind("\\begin", 0, i0):i0 + 20].replace("\n", " ")[:600] if i0 > 0 else "not found")
    dt = sp.zeros(6)
    dt[1, :] = -sp.Rational(1, 3) * Pv
    g57 = sp.simplify((dt * g0 - g0 * dt) + 2 * beta0 * dt)
    pr10 = sp.Rational(2, 9) * sp.Matrix([[0, 0, 2 - 2 / N ** 2, -11 * N + 11 / N, 11 + 16 / N ** 2, -2 * N - 25 / N]])
    print("    row 1 of [dt,g0]+2b0 dt:", list(g57[0, :]), " (Eq. 5.9 says 2P:", list(2 * Pv), ")")
    print("    row 2 minus Eq. (5.10) correction:", sp.simplify(g57[1, :] - pr10).tolist())
    # [3]
    for sch in ("HV", "NDR"):
        r = g[sch][0, 2:6]
        x = r[1]
        y = sp.simplify(r[0] + x / N)
        ok = sp.simplify(r - sp.Matrix([[-x / N + y, x, -x / N - y, x]])) == sp.zeros(1, 4)
        print("[3]", sch, "Q1 row = x P + y (1,0,-1,0): x =", x, " y =", sp.factor(y), " consistent:", ok)
    # [4] GH NNLO formula, numeric random matrices
    import random
    random.seed(3)
    rm = lambda: sp.Matrix(4, 4, lambda i, j: sp.Rational(random.randint(-9, 9), random.randint(1, 5)))
    g0n, g1a, g2a, r1, r2 = rm(), rm(), rm(), rm(), rm()
    b0, b1 = sp.Rational(7, 3), sp.Rational(-5, 2)
    a = sp.Symbol("a")
    F = sp.eye(4) - a * r1 - a ** 2 * (r2 - r1 ** 2)
    ga = a * g0n + a ** 2 * g1a + a ** 3 * g2a
    beta = -2 * a * (b0 * a + b1 * a ** 2)          # mu da/dmu with a = alpha_s/4pi
    Fi = sp.simplify(sp.series(F.inv(), a, 0, 4).removeO()) if False else None
    # gamma_0 = F gamma_a F^-1 + (mu dF/dmu) F^-1 ;  mu dF/dmu = F'(a) beta(a)
    Finv = sp.eye(4) + a * r1 + a ** 2 * (r2 - r1 ** 2) + a ** 2 * r1 ** 2 + a ** 3 * sp.zeros(4)
    # exact series inverse to O(a^3)
    X = a * r1 + a ** 2 * (r2 - r1 ** 2)
    Finv = sp.eye(4) + X + X * X + X * X * X
    g0new = sp.expand(F * ga * Finv - sp.diff(F, a) * beta * Finv)   # gamma = -(mu dZ/dmu) Z^-1
    c2 = g0new.applyfunc(lambda e: sp.expand(e).coeff(a, 2))
    c3 = g0new.applyfunc(lambda e: sp.expand(e).coeff(a, 3))
    nlo = g1a - (r1 * g0n - g0n * r1) - 2 * b0 * r1
    nnlo = g2a - (r2 * g0n - g0n * r2) - (r1 * g1a - g1a * r1) + r1 * (r1 * g0n - g0n * r1) - 4 * b0 * r2 - 2 * b1 * r1 + 2 * b0 * r1 ** 2
    print("[4] GH NLO formula:", c2 == nlo, "  GH NNLO formula (as quoted by the worker):", sp.simplify(c3 - nnlo) == sp.zeros(4))


if __name__ == "__main__":
    main(sys.argv[1])
