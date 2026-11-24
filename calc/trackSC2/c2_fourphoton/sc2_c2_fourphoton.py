"""SC2 / C2: independent second computation of the theory-A four-photon local term.

Claim (results_index C2, trackF.tex Sec. 5.1, referee calc/refFF/r2,r3): with the charged tower
(Dirac levels m_k^2 = 2 w k, weights g_k(n)/2 of ((1+q)/(1-q))^n, plus the zero mode = 1/2 massless Dirac
for the gamma5-even part) and a 4D gauge field, the (a^2)^2 local term of the one-loop action vanishes,
so BMHV's finite quartic counterterm is not needed.

Method here (different from refFF, which expanded ln((l+a)^2+m^2) with a sharp cutoff and summed levels
AFTER the l-integral):
  * diagrammatic: -(1/4) tr[(S a-slash)^4] with explicit 4x4 Euclidean gamma matrices, S = (-i lslash+m)/(l^2+m^2);
  * angular average by the S^3 moment formula (not an explicit c-integral);
  * the level sum is done FIRST, at fixed l, in proper time  sum_k g_k D_k^{-j} = (1/G(j)) int dt t^{j-1} e^{-t l^2} coth^n(wt),
    then the l-integral, either with no cutoff at all, or with a smooth Gaussian cutoff exp(-l^2/L^2)
    (refFF used a sharp cutoff).
Units: coefficient of (a^2)^2 per Dirac fermion with measure d^4l/pi^2  (refFF: c4 per 'ln' = -1/12, Dirac = 2 c4 = -1/6).
"""
import sympy as sp, mpmath as mp, itertools, sys

I = sp.I
# Euclidean gamma matrices, {g_mu,g_nu} = 2 delta (chiral basis)
s = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
Z2 = sp.zeros(2); E2 = sp.eye(2)
def blk(a, b, c, d): return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))
G = [blk(Z2, -I * s[k], I * s[k], Z2) for k in range(3)] + [blk(Z2, E2, E2, Z2)]
for a in range(4):
    for b in range(4):
        assert G[a] * G[b] + G[b] * G[a] == 2 * (1 if a == b else 0) * sp.eye(4)

l = sp.symbols('l1:5', real=True); m, u, D = sp.symbols('m u D', positive=True)
lsl = sum((G[i] * l[i] for i in range(4)), sp.zeros(4))
N = -I * lsl + m * sp.eye(4)          # S = N / (l^2+m^2)
# constant field a along direction 1:  a-slash = a G[0];  (a^2)^2 coefficient of -(1/4) tr[(S aslash)^4]
X = N * G[0]
num = sp.expand(-sp.Rational(1, 4) * (X * X * X * X).trace())   # times 1/(l^2+m^2)^4
num = sp.Poly(num, *l)

def sphere_avg(mono):
    # <prod l_i^{e_i}> over S^3 of radius r: prod (e_i-1)!! / (4*6*...*(4+2s-2)) r^{2s}, zero if any e_i odd
    if any(e % 2 for e in mono): return 0
    s_ = sum(mono) // 2
    numr = 1
    for e in mono: numr *= sp.factorial2(e - 1) if e > 0 else 1
    den = 1
    for i in range(s_): den *= 4 + 2 * i
    return sp.Rational(numr, den) * u**s_          # u = l^2
avg = sum(c * sphere_avg(mono) for mono, c in num.terms())
F = sp.simplify(avg / (u + m**2)**4)          # angular-averaged integrand, per Dirac, coefficient of (a^2)^2
print("angular-averaged integrand F(u=l^2,m) =", sp.factor(F))
print("massless integrand F(u,0) =", sp.simplify(F.subs(m, 0)), "  (zero for l != 0: the bare value is a pure IR/surface term)")
# d^4l/pi^2 = u du
per_level = sp.integrate(sp.simplify(F * u), (u, 0, sp.oo))
print("per-level  int d^4l/pi^2 F =", sp.simplify(per_level), " (m-independent; refFF: 2 c4 = -1/6 per Dirac)")
ok = sp.simplify(per_level + sp.Rational(1, 6)) == 0

# rewrite F in D = u + m^2:  F = sum_j b_j(u) D^{-j}
Fd = sp.expand(sp.simplify(F.subs(m**2, D - u) * D**4))
Fd = sp.Poly(Fd, D)
b = {4 - k[0]: sp.factor(c) for k, c in Fd.terms()}
print("F = sum_j b_j(u) D^-j with", b)
assert 0 not in b
# tower sum at fixed u:  sum_k g_k D_k^{-j} = int dt t^{j-1}/G(j) e^{-t u} K_n(t),  K_n = coth^n(w t), w = 1.
# l-integral with Gaussian cutoff exp(-u/L^2):  int du u * b_j(u) e^{-(t+eps)u}, eps = 1/L^2
t, eps = sp.symbols('t epsilon', positive=True)
kern = 0
for j, bj in b.items():
    pj = sp.Poly(bj, u)
    for (p,), c in pj.terms():
        kern += c * sp.gamma(p + 2) / (t + eps)**(p + 2) * t**(j - 1) / sp.gamma(j)
kern = sp.simplify(kern)
print("t-kernel (Gaussian cutoff eps=1/L^2):", sp.factor(kern))
# REVISED after refSC2 (referee_report_secondcodes.md): the kernel vanishes pointwise at eps = 0 but int_0^oo K_eps dt = -1/6
# for every eps, i.e. K_eps -> -(1/6) delta(t).  Setting eps = 0 before the t integral is NOT allowed; there is no
# "exact zero without cutoff".  The no-cutoff sum-first value is +1/12 (Weyl); see sc2_c2_surface.py for the correct argument.
kint = sp.simplify(sp.integrate(kern, (t, 0, sp.oo)))
print("int_0^oo t-kernel dt =", kint, " for every eps (kernel -> -(1/6) delta(t) as eps -> 0, NOT 0)")
ok &= sp.simplify(kint + sp.Rational(1, 6)) == 0
kf = sp.lambdify((t, eps), kern, 'mpmath')

mp.mp.dps = 30
def tower(n, L2):
    """Weyl-equivalent: 1/2 x [sum_k g_k F_k] with g_0 = 1; proper time weight coth^n(t)."""
    e = 1 / mp.mpf(L2)
    f = lambda tt: kf(tt, e) * mp.coth(tt)**n
    return mp.mpf(1) / 2 * mp.quad(f, [0, e, 10 * e, 1, 10, mp.inf])
def bare(L2):  # k = 0 only, massless: coth^n -> 1
    e = 1 / mp.mpf(L2)
    return mp.mpf(1) / 2 * mp.quad(lambda tt: kf(tt, e), [0, e, 10 * e, 1, mp.inf])
print("\nWeyl-equivalent (a^2)^2 coefficient, units e^4 Y^4/16pi^2, Gaussian cutoff exp(-l^2/L^2) on the unshifted momentum")
b0 = bare(100)
print("  bare zero mode (any L):", mp.nstr(b0, 12), "  (refFF sharp cutoff: -1/12)")
ok &= abs(b0 + mp.mpf(1) / 12) < 1e-20
nn = sp.symbols('n')
lead = sp.simplify(sp.Rational(1, 2) * sp.integrate(kern.subs(eps, 1) * t**(-nn), (t, 0, sp.oo), conds='none'))
print("  leading small-t law: tower ~ (L^2/w)^n x", lead, "  (-> -1/12 as n->0 at fixed L: the non-commuting limit, trackF (iii))")
leadf = sp.lambdify(nn, lead, 'mpmath')
for n in (-0.5, -0.2, -1.5):
    row = [tower(n, L2) for L2 in (1e2, 1e4, 1e6)]
    asy = [leadf(n) * mp.mpf(L2)**n for L2 in (1e2, 1e4, 1e6)]
    print(f"  n={n:+.1f}: tower at L^2/w = 1e2,1e4,1e6:", [mp.nstr(v, 5) for v in row],
          "  law:", [mp.nstr(v, 5) for v in asy])
    ok &= abs(row[2] / asy[2] - 1) < 2e-2 and abs(row[2]) < abs(row[1]) < abs(row[0])
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)
