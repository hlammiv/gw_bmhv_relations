"""
J13b literature check (no loop integrals): the NLO scheme relation of BJLW hep-ph/9211304 eq. (2.12),
    gamma1_HV - gamma1_NDR = [Delta r, gamma0] + 2 beta0 Delta r,   Delta r = r_HV - r_NDR,
on the 6x6 QCD sector (Q1..Q6) with symbolic N and f, inputs transcribed from the paper:
    gamma0: appendix A (l. 1920-1956);  Delta r: eqs. (3.8), (3.9) (current-current) and (3.12)-(3.13)
    (penguins: Q2 -> -P/3, Q3 -> -2P/3, others 0, P = (0,0,-1/N,1,-1/N,1));  gamma1: Table 5 (l. 2134-2210).
Also: eq. (5.9)/(5.10) (NDR, basis change Q -> Qt) from eq. (5.7) with Delta~r = -P/3 in row 2, and the
penguin-vector decomposition of the Q1 row (x P + y (1,0,-1,0) on (Q3..Q6)).
NNLO: the Gorbahn-Haisch hep-ph/0411071 relation (eq. nnlogammareference) is re-derived numerically from
Z_0 = [1 - a r1 - a^2 (r2 - r1^2)] Z_a with random matrices.
"""
import sympy as sp
import random

N, f = sp.symbols("N f")
R = sp.Rational
CF = (N ** 2 - 1) / (2 * N)
b0 = R(11, 3) * N - R(2, 3) * f

g0 = sp.Matrix([
    [-6 / N, 6, 0, 0, 0, 0],
    [6, -6 / N, -R(2, 3) / N, R(2, 3), -R(2, 3) / N, R(2, 3)],
    [0, 0, -R(22, 3) / N, R(22, 3), -R(4, 3) / N, R(4, 3)],
    [0, 0, 6 - R(2, 3) * f / N, -6 / N + R(2, 3) * f, -R(2, 3) * f / N, R(2, 3) * f],
    [0, 0, 0, 0, 6 / N, -6],
    [0, 0, -R(2, 3) * f / N, R(2, 3) * f, -R(2, 3) * f / N, -6 * (N ** 2 - 1) / N + R(2, 3) * f]])
P = sp.Matrix([[0, 0, -1 / N, 1, -1 / N, 1]])
dr = sp.zeros(6)
cc = sp.Matrix([[2 * N - 4 / N, 2], [2, 2 * N - 4 / N]])
dr[0:2, 0:2] = cc
dr[2:4, 2:4] = cc
dr[4:6, 4:6] = sp.Matrix([[2 * N - 8 / N, 6], [4, 4 * N - 8 / N]])
dr[1, :] += -R(1, 3) * P
dr[2, :] += -R(2, 3) * P

# Table 5 (NDR, HV), entries (i,j), i,j <= 6
T = {
    (1, 1): (-R(22, 3) - R(57, 2) / N ** 2 - R(2, 3) * f / N, -R(110, 3) - R(57, 2) / N ** 2 + R(44, 3) * N ** 2 + (R(14, 3) / N - R(8, 3) * N) * f),
    (1, 2): (39 / N - R(19, 6) * N + R(2, 3) * f, 39 / N + R(23, 2) * N - 2 * f),
    (1, 3): (-R(2, 3) / N + 3 * N, -4 / N + 3 * N), (1, 4): (-R(7, 3), 1),
    (1, 5): (R(16, 3) / N - 3 * N, 2 / N - 3 * N), (1, 6): (-R(7, 3), 1),
    (2, 1): (39 / N - R(19, 6) * N + R(2, 3) * f, 39 / N + R(23, 2) * N - 2 * f),
    (2, 2): (-R(22, 3) - R(57, 2) / N ** 2 - R(2, 3) * f / N, -R(110, 3) - R(57, 2) / N ** 2 + R(44, 3) * N ** 2 + (R(14, 3) / N - R(8, 3) * N) * f),
    (2, 3): (-R(32, 27) + R(86, 27) / N ** 2, -R(56, 27) + R(86, 27) / N ** 2),
    (2, 4): (-R(230, 27) / N + R(176, 27) * N, -R(140, 27) / N + R(110, 27) * N),
    (2, 5): (-R(122, 27) - R(94, 27) / N ** 2, -R(128, 27) - R(58, 27) / N ** 2),
    (2, 6): (R(130, 27) / N + R(86, 27) * N, R(148, 27) / N + R(38, 27) * N),
    (3, 3): (-R(262, 27) - R(1195, 54) / N ** 2 + (-R(10, 3) / N + 3 * N) * f, -R(1102, 27) - R(1195, 54) / N ** 2 + R(44, 3) * N ** 2 + (R(2, 3) / N + N / 3) * f),
    (3, 4): (R(593, 27) / N + R(533, 54) * N + f / 3, R(773, 27) / N + R(1061, 54) * N - f),
    (3, 5): (-R(244, 27) - R(188, 27) / N ** 2 + (R(10, 3) / N - 3 * N) * f, -R(256, 27) - R(116, 27) / N ** 2 + (2 / N - 3 * N) * f),
    (3, 6): (R(260, 27) / N + R(172, 27) * N - f / 3, R(296, 27) / N + R(76, 27) * N + f),
    (4, 3): (R(113, 3) / N + R(17, 6) * N + (-R(2, 27) + R(74, 27) / N ** 2) * f, 31 / N + R(35, 2) * N + (-R(110, 27) + R(86, 27) / N ** 2) * f),
    (4, 4): (-12 - R(57, 2) / N ** 2 + (-R(182, 27) / N + R(110, 27) * N) * f, -R(104, 3) - R(57, 2) / N ** 2 + R(44, 3) * N ** 2 + (-R(14, 27) / N + R(38, 27) * N) * f),
    (4, 5): (R(32, 3) / N - 6 * N + (-R(56, 27) + R(2, 27) / N ** 2) * f, 4 / N - 6 * N + (-R(128, 27) - R(58, 27) / N ** 2) * f),
    (4, 6): (-R(14, 3) + (-R(20, 27) / N + R(74, 27) * N) * f, 2 + (R(148, 27) / N + R(38, 27) * N) * f),
    (5, 3): ((R(20, 3) / N - 3 * N) * f, (R(8, 3) / N - 3 * N) * f), (5, 4): (-R(11, 3) * f, f / 3),
    (5, 5): (R(137, 6) + R(15, 2) / N ** 2 + (-R(20, 3) / N + 3 * N) * f, -R(71, 6) + R(15, 2) / N ** 2 + R(44, 3) * N ** 2 + N * f / 3),
    (5, 6): (3 / N - R(100, 3) * N + R(11, 3) * f, 3 / N - R(40, 3) * N - f / 3),
    (6, 3): ((-R(56, 27) - R(178, 27) / N ** 2) * f, (-R(128, 27) - R(94, 27) / N ** 2) * f),
    (6, 4): ((R(250, 27) / N - R(16, 27) * N) * f, (R(202, 27) / N + R(20, 27) * N) * f),
    (6, 5): (-18 / N - R(71, 2) * N + (R(178, 27) + R(74, 27) / N ** 2) * f, -18 / N + R(107, 6) * N + (-R(74, 27) + R(86, 27) / N ** 2) * f),
    (6, 6): (R(479, 6) + R(15, 2) / N ** 2 - R(203, 6) * N ** 2 + (-R(452, 27) / N + R(200, 27) * N) * f, -R(17, 6) + R(15, 2) / N ** 2 - R(9, 2) * N ** 2 + (-R(68, 27) / N + R(56, 27) * N) * f),
}
g1n, g1h = sp.zeros(6), sp.zeros(6)
for (i, j), (a, b) in T.items():
    g1n[i - 1, j - 1], g1h[i - 1, j - 1] = a, b


def main():
    out = []
    pr = lambda *a: (print(*a), out.append(" ".join(str(x) for x in a)))
    rhs = dr * g0 - g0 * dr + 2 * b0 * dr
    diff = (g1h - g1n - rhs).applyfunc(sp.simplify)
    pr("[1] BJLW eq. (2.12) on Q1..Q6, symbolic N, f: residual matrix =", diff.tolist())
    pr("    all 36 entries satisfied:", diff == sp.zeros(6))
    pen = (g1h - g1n)[:, 2:6].applyfunc(sp.factor)
    pr("    HV - NDR penguin columns (Q3..Q6) per row:", pen.tolist())
    # same with the penguin rows of Delta r switched off: what the penguin Delta r contributes
    dr0 = dr.copy(); dr0[1, :] -= -R(1, 3) * P; dr0[2, :] -= -R(2, 3) * P
    rhs0 = dr0 * g0 - g0 * dr0 + 2 * b0 * dr0
    pr("    contribution of the one-loop penguin Delta r rows to the two-loop HV - NDR (Q3..Q6 columns):",
       (rhs - rhs0)[:, 2:6].applyfunc(sp.factor).tolist())
    # eq. (5.10): Delta~r_NDR = -P/3 in row 2 (basis Qt minus basis Q)
    dt = sp.zeros(6); dt[1, :] = -R(1, 3) * P
    r510 = (dt * g0 - g0 * dt + 2 * b0 * dt).applyfunc(sp.factor)
    pr("[2] eq. (5.7) with Delta~r: row 2 =", r510[1, :].tolist())
    pr("    BJLW eq. (5.10): (2/9)(0,0,2-2/N^2,-11N+11/N,11+16/N^2,-2N-25/N); difference =",
       sp.simplify(r510[1, :] - R(2, 9) * sp.Matrix([[0, 0, 2 - 2 / N ** 2, -11 * N + 11 / N, 11 + 16 / N ** 2, -2 * N - 25 / N]])))
    pr("    row 1 (eq. 5.9 says +2P):", sp.simplify(r510[0, :] - 2 * P).tolist(), "(zero = agrees)")
    # Q1 row decomposition
    for nm, g in (("NDR", g1n), ("HV", g1h)):
        x = g[0, 3]
        y = sp.simplify(-g[0, 2] - x / N)
        ok = sp.simplify(g[0, 4] - (-x / N + y)) == 0 and sp.simplify(g[0, 5] - x) == 0
        pr("[3] gamma1_%s(Q1) on (Q3..Q6) = x P + y (1,0,-1,0)*(-1):  x =" % nm, x, " y =", sp.factor(y), " consistent:", ok)
    pr("    => closed-loop insertion of Qt1 (HV Fierz: gamma_HV(Qt1) = gamma_HV(Q1)): x_HV = 1;  NDR (eq. 5.9): x = -7/3 + 2 = -1/3")
    # [4] NNLO relation of Gorbahn-Haisch, numerically from the finite renormalization
    random.seed(1)
    n = 3
    M = lambda: sp.Matrix(n, n, lambda i, j: sp.Rational(random.randint(-9, 9), random.randint(1, 5)))
    g0r, g1a, g2a, r1, r2 = M(), M(), M(), M(), M()
    B0, B1 = sp.Rational(7, 3), sp.Rational(5, 2)
    a = sp.Symbol("a")
    F = sp.eye(n) - a * r1 - a ** 2 * (r2 - r1 * r1)       # Z_0 = F Z_a, gamma = -(dZ/dln mu) Z^-1 (GH eq. gammaintermsofbeta)
    Fi = (sp.eye(n) + a * r1 + a ** 2 * r2)                 # F^{-1} to O(a^2)
    # gamma_0 = F gamma_a F^-1 - F'(a) beta(a) F^-1  (the O(eps) part of beta drops in the 4D limit)
    beta = -2 * a * (B0 * a + B1 * a ** 2)                  # d a / d ln mu in 4 dimensions
    ga = a * g0r + a ** 2 * g1a + a ** 3 * g2a
    g0new = (F * ga * Fi - sp.diff(F, a) * beta * Fi).applyfunc(lambda e: sp.series(sp.expand(e), a, 0, 4).removeO())
    c1 = g0new.applyfunc(lambda e: sp.expand(e).coeff(a, 2))
    c2 = g0new.applyfunc(lambda e: sp.expand(e).coeff(a, 3))
    gh1 = g1a - (r1 * g0r - g0r * r1) - 2 * B0 * r1
    gh2 = (g2a - (r2 * g0r - g0r * r2) - (r1 * g1a - g1a * r1) + r1 * (r1 * g0r - g0r * r1) - 4 * B0 * r2
           - 2 * B1 * r1 + 2 * B0 * r1 * r1)
    pr("[4] Gorbahn-Haisch NLO relation reproduced:", (c1 - gh1).applyfunc(sp.simplify) == sp.zeros(n),
       "  NNLO relation (eq. nnlogammareference) reproduced:", (c2 - gh2).applyfunc(sp.simplify) == sp.zeros(n))
    open(__file__.replace(".py", ".out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
