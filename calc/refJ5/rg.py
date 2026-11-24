"""Referee J5: own RG bookkeeping (no worker code).  mu d a/d mu = -2 a^2 (b0 + b1 a + b2 a^2 + ...).
Two couplings (a, xi).  Scheme N: beta_N(aN), d xiN/dlnmu = -2 gamma_N(aN, xiN) xiN.
Scheme B:  aN = a F(a,xi),  xiN = xi G(a,xi).  Chain rule, solved order by order with unknown coefficients."""
import sympy as sp
a, xi = sp.symbols('a xi')
b0, b1, b2, b3 = sp.symbols('b0 b1 b2 b3')
R = sp.Rational

def tr(e, n):
    e = sp.expand(e)
    return sum(e.coeff(a, k) * a**k for k in range(0, n + 1))

def texp(z, n):
    out, term = 1, 1
    for k in range(1, n + 1):
        term = tr(term * z / k, n); out += term
    return out

def conv(zg2, zxi, gamN, n):
    """aN = a exp(zg2) (zg2 = 2 z_g), xiN = xi exp(zxi); returns beta_B (through a^(n+2)), beta_xi^B"""
    F, G = texp(zg2, n), texp(zxi, n)
    aN, xN = a * F, xi * G
    u = sp.symbols('u0:%d' % (n + 1)); w = sp.symbols('w1:%d' % (n + 2))
    BB = -2 * a**2 * sum(u[k] * a**k for k in range(n + 1))
    BX = xi * sum(w[k - 1] * a**k for k in range(1, n + 2))
    N = n + 2
    bN = -2 * aN**2 * (b0 + b1 * aN + b2 * aN**2 + b3 * aN**3)
    e1 = tr(sp.diff(aN, a) * BB + sp.diff(aN, xi) * BX - bN, N)
    e2 = tr(sp.diff(xN, a) * BB + sp.diff(xN, xi) * BX + 2 * gamN(aN, xN, n + 1) * xN, n + 1)
    sol = {}
    for k in range(0, n + 1):          # triangular
        s1 = sp.solve(sp.expand(e2.coeff(a, k + 1)).subs(sol).doit(), w[k])[0]; sol[w[k]] = sp.expand(s1)
        s0 = sp.solve(sp.expand(e1.coeff(a, k + 2)).subs(sol).doit(), u[k])[0]; sol[u[k]] = sp.expand(s0)
    return [sol[x] for x in u], [sol[x] for x in w[:n + 1]]

print("== general: z_g = c1 a + c2(xi) a^2, z_xi = e1(xi) a + e2(xi) a^2, gamma_N = g1(xi) a + g2(xi) a^2")
c1 = sp.Symbol('c1'); c2 = sp.Function('c2')(xi); e1 = sp.Function('e1')(xi); e2 = sp.Function('e2')(xi)
g1 = sp.Function('g1'); g2 = sp.Function('g2')
def gam_gen(x, y, n):
    # expand g_i(y) around xi to the needed order: y = xi(1 + e1 a + ...)
    dy = sp.expand(y - xi)
    G1 = g1(xi) + sp.diff(g1(xi), xi) * dy + sp.diff(g1(xi), xi, 2) * dy**2 / 2
    return tr(G1 * x + g2(xi) * x**2, 2)
uB, wB = conv(2 * (c1 * a + c2 * a**2), e1 * a + e2 * a**2, gam_gen, 2)
print("  b0B =", uB[0], "; b1B =", uB[1]); print("  b2B - b2 =", sp.expand(uB[2] - b2))
print("  beta_xi^B/xi at O(a):", wB[0])

print("== abelian: aN = a exp(-zA), xiN = xi exp(zA), gamma_N = -beta_N/(2 aN) (a xi RG invariant)")
A, B, d0, d1, d2 = sp.symbols('A B d0 d1 d2')
def gam_ab(x, y, n):
    return tr(-x * (b0 + b1 * x + b2 * x**2 + b3 * x**3), n + 1)
for nm, z2, z3 in (("zA2(xi), zA3(xi) general", sp.Function('z2')(xi), sp.Function('z3')(xi)),
                   ("zA2 = A + B xi, zA3 = d0 + d1 xi + d2 xi^2", A + B * xi, d0 + d1 * xi + d2 * xi**2)):
    zA = z2 * a**2 + z3 * a**3
    uB, wB = conv(-zA, zA, gam_ab, 3)
    print(" ", nm)
    print("    b0B - b0, b1B - b1:", sp.expand(uB[0] - b0), sp.expand(uB[1] - b1))
    print("    b2B - b2N =", sp.factor(sp.expand(uB[2] - b2), deep=False))
    print("    b3B - b3N =", sp.collect(sp.expand(uB[3] - b3), xi))
    inv = [sp.simplify(wB[k] - 2 * uB[k]) for k in range(4)]
    print("    a xi invariant in B (beta_xi/xi = -beta/a):", inv)
print("== numbers (b0 = -2/3 T2, b1 = -2 T4, zA2 = (199-61 xi)/216 T4):")
print("   b2B - b2N [T2 T4] =", R(-2, 3) * R(199, 216), "; b2B[T2T4] =", R(11, 9) + R(-2, 3) * R(199, 216),
      "; b3 xi-term from two-loop data [T4^2] =", -(-2) * R(-61, 216), "xi")
print("== one-coupling view: aN = a (1 - B kappa a - A a^2), kappa = a xi fixed")
kap = sp.Symbol('kappa')
aN = a * (1 - B * kap * a - A * a**2)
bN = -2 * aN**2 * (b0 + b1 * aN + b2 * aN**2 + b3 * aN**3)
bBk = sp.expand(sp.series(bN / sp.diff(aN, a), a, 0, 6).removeO())
print("   b1B - b1 =", sp.expand(bBk.coeff(a, 3) / (-2) - b1), "; b2B(kappa) - b2N =", sp.expand(bBk.coeff(a, 4) / (-2) - b2), " (kappa = a xi: these terms are 4- and 5-loop)")
print("== non-abelian: -2(b0 + gamma_G1), b0 = 11/3 CA - 2/3 S2, gamma_G1 = (-13/6 + xi/2) CA + 2/3 S2:")
CA, S2 = sp.symbols('CA S2')
print("  ", sp.factor(-2 * (R(11, 3) * CA - R(2, 3) * S2 + (-R(13, 6) + xi / 2) * CA + R(2, 3) * S2)))
print("== photon T: RG invariance of a/T; T = 1 + sum a^i t_ij L^j, L = ln(Q^2/mu^2)")
Ls = sp.Symbol('L')
ts = {(i, j): sp.Symbol('t%d%d' % (i, j)) for i in range(1, 4) for j in range(0, i + 1)}
T = 1 + sum(a**i * sum(ts[(i, j)] * Ls**j for j in range(0, i + 1)) for i in range(1, 4))
beta = -2 * a**2 * (b0 + b1 * a + b2 * a**2)
eq = tr(sp.expand(beta / a * T - (-2 * sp.diff(T, Ls) + beta * sp.diff(T, a))), 3)
sol = sp.solve([eq.coeff(a, i).coeff(Ls, j) for i in range(1, 4) for j in range(0, 4)], [ts[(1, 1)], ts[(2, 1)], ts[(2, 2)], ts[(3, 1)], ts[(3, 2)], ts[(3, 3)]], dict=True)[0]
print("  ", sol)
