"""SC2 / C2 revision: shift invariance of the constant-field one-loop function and its a^4 surface term.

W(a; Lambda) = int_{|l|<Lambda} d^4l/pi^2 f(|l + a|),  f(r) = sum_k g_k ln(r^2 + m_k^2)   (Weyl-equivalent units;
zero mode k = 0 included with m_0 = 0; Dirac levels weight g_k/2 x 2 ln).  Constant a is pure gauge, so a gauge-invariant
result has W(a) = W(0).

[P] W(a) - W(0) = int_{|y-a|<Lambda} f - int_{|y|<Lambda} f depends only on f in the shell Lambda - |a| < r < Lambda + |a|.
    So f may be replaced by a function that is smooth inside r < Lambda/2 without changing W(a) - W(0); then Taylor expansion
    under the integral is legal, and by isotropy (average of (a.d)^4 = (a^2)^2 Laplacian^2 / 8 in 4D) and Gauss,
        c4(Lambda) = [a^4 coefficient] = Lambda^3 (Lap f)'(Lambda) / 96,   Lap f = f'' + 3 f'/r.
    Only f at r = Lambda enters: no IR input, the zero mode included.  (For f = ln r^2, Lap^2 ln r^2 = -16 pi^2 delta^4(l):
    the bare zero-mode value -1/12 sits entirely in a delta function at l = 0, which is why the pointwise
    diagram integrand F(u, 0) = 0 and the pointwise sum-first integral gives +1/12, see refSC2/r1b.)
Checks [S]:
  (1) per level, the formula reproduces refFF/r2's closed form c4(L, m) = -(1/12) L^4 (L^2 + 3m^2)/(L^2 + m^2)^3;
  (2) for f = r^{2n}:  c4 = n(n^2-1)/12 Lambda^{2n};  the tower f ~ -Gamma(-n) w^{-n} r^{2n} at large r gives
      c4 -> Gamma(1-n)(n^2-1)/12 (Lambda^2/w)^n  -> 0 for n < 0  (and -1/12 at n -> 0 for fixed Lambda: limits do not commute);
  (3) the exact tower value from proper time, f = -int dt/t e^{-t r^2} coth^n(w t):
      c4 = -(Lambda^4/96) int dt (24 t - 8 t^2 Lambda^2) e^{-t Lambda^2} coth^n(w t), numerically, vs (2) and refFF/r3's printed
      numbers (-5.541e-3, -5.539e-4, -5.539e-5 at n = -0.5, Lambda^2/w = 1e2, 1e4, 1e6);
  (4) the pointwise (sum-first, no cutoff) value: sum_{k>=1} (g_k/2) x (-1/6) = +1/12 by the Abel sum sum_k g_k = 0 (g_0 = 1),
      i.e. the referee's number (refSC2/r1b); it misses exactly the zero mode's -1/12, which is the delta-function term.
"""
import sympy as sp, mpmath as mp, sys
r, L, m, n, t = sp.symbols('r Lambda m n t', positive=True)
ok = True
def c4(f):
    lap = sp.diff(f, r, 2) + 3 * sp.diff(f, r) / r
    return sp.simplify((L**3 * sp.diff(lap, r) / 96).subs(r, L))
# (1)
c4m = sp.factor(c4(sp.log(r**2 + m**2)))
ref = -sp.Rational(1, 12) * L**4 * (L**2 + 3 * m**2) / (L**2 + m**2)**3
print("(1) per level: c4(Lambda, m) =", c4m, "  equals refFF/r2:", sp.simplify(c4m - ref) == 0)
ok &= sp.simplify(c4m - ref) == 0
print("    m = 0 (bare zero mode):", sp.simplify(c4m.subs(m, 0)), "  for every Lambda")
# (2)
cpow = sp.factor(sp.simplify(c4(r**(2 * n)) / L**(2 * n)))
print("(2) f = r^(2n):  c4 / Lambda^(2n) =", cpow)
ok &= sp.simplify(cpow - n * (n**2 - 1) / 12) == 0
law = sp.simplify(-sp.gamma(-n) * cpow)
print("    tower leading law: c4 = (Lambda^2/w)^n x", sp.simplify(sp.gammasimp(law)), " ; n -> 0 at fixed Lambda:", sp.limit(law, n, 0))
# (3)
mp.mp.dps = 25
def tower(nv, L2):
    f = lambda tt: (24 * tt - 8 * tt**2 * L2) * mp.exp(-tt * L2) * mp.coth(tt)**nv
    return -L2**2 / 96 * mp.quad(f, [0, 1 / L2, 10 / L2, 1, mp.inf])
lawf = sp.lambdify(n, law, 'mpmath')
print("(3) exact tower c4 (Weyl units), sharp cutoff on the unshifted momentum:")
refFF = {1e2: -5.541e-3, 1e4: -5.539e-4, 1e6: -5.539e-5}
for nv in (-0.5, -0.2, -1.5):
    vals = [tower(nv, mp.mpf(L2)) for L2 in (1e2, 1e4, 1e6)]
    lw = [lawf(nv) * mp.mpf(L2)**nv for L2 in (1e2, 1e4, 1e6)]
    print(f"    n={nv:+.1f}: ", [mp.nstr(v, 5) for v in vals], "  law:", [mp.nstr(v, 5) for v in lw])
    if nv == -0.5:
        good = all(abs(v / refFF[L2] - 1) < 1e-3 for v, L2 in zip(vals, (1e2, 1e4, 1e6)))
        print("      refFF/r3 printed:", list(refFF.values()), " agree:", good); ok &= good
    ok &= abs(vals[2] / lw[2] - 1) < 2e-2 and abs(vals[2]) < abs(vals[0])
print("    zero mode alone (coth^0 = 1):", mp.nstr(tower(0, mp.mpf(100)), 12), " (-1/12)")
ok &= abs(tower(0, mp.mpf(100)) + mp.mpf(1) / 12) < 1e-20
# (4)
print("(4) pointwise sum-first value: sum_{k>=1} (g_k/2)(-1/6) = -(1/12)(Abel sum_k g_k - g_0) = -(1/12)(0 - 1) = +1/12;")
print("    the difference to (3), -1/12, is the bare zero mode's coefficient, carried by Lap^2 ln r^2 = -16 pi^2 delta^4(l):")
d = sp.symbols('d')
lapln = sp.simplify(sp.diff(sp.log(r**2), r, 2) + 3 * sp.diff(sp.log(r**2), r) / r)
print("    Lap ln r^2 =", lapln, " (= 4/r^2, harmonic-function Green kernel: Lap(1/r^2) = -4 pi^2 delta^4) -> int Lap^2 ln r^2 d^4l/pi^2 = 2 Lambda^3 (Lap f)'|_Lambda =",
      sp.simplify(2 * L**3 * sp.diff(lapln, r).subs(r, L)), "; c4 = that/(24*8) =", sp.Rational(-16, 192))
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)
