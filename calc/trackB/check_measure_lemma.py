"""Track B, Lemma 1 (DR hat-measure) and the hat-tensor-reduction factor.

dmu_eps(m) := d^n phat/(2 pi)^n, n = -2 eps.  For g = g(phat^2):
   int dmu_eps g = (4pi)^eps/Gamma(-eps) int_0^oo ds s^(-1-eps) g(s)
                 = -(4pi)^eps/Gamma(1-eps) int_0^oo ds s^(-eps) g'(s)      (analytic continuation)
Claims:  (a) -> g(0) - g(oo) as eps->0 when both limits exist;
         (b) if g ~ c1 ln s + c0 at large s: -> g(0) - c0 - c1 (1/eps + ln 4pi - gamma_E) + O(eps);
         (c) int d^d l (lhat^2)^j F(l^2) = [Gamma(n/2+j)Gamma(d/2)/(Gamma(n/2)Gamma(d/2+j))] int d^d l (l^2)^j F(l^2),
             a prefactor that is O(n) for j>=1  (checked for real non-integer n by direct radial integration).
"""
from mpmath import mp, mpf, quad, gamma, pi, log, exp, euler, inf, diff
mp.dps = 30

def hatint(g, eps):
    gp = lambda s: diff(g, s, h=s * mpf("1e-8"))
    # substitute s = e^t so that slowly decaying tails s^(-1-eps) are integrated reliably
    T = 60 / eps
    pts = [-80, -20, 0, 5, 20] + [T * k / 8 for k in range(1, 9)]
    return -(4 * pi) ** eps / gamma(1 - eps) * quad(lambda t: exp(t * (1 - eps)) * gp(exp(t)), sorted(set(pts)))

print("(a) finite limits: int dmu g -> g(0) - g(oo)")
tests = {
    "1/(1+s)            [g0=1, goo=0]": (lambda s: 1 / (1 + s), 1, 0),
    "s/(1+s)            [g0=0, goo=1]": (lambda s: s / (1 + s), 0, 1),
    "(2+5s)/(1+3s)+e^-s [g0=3, goo=5/3]": (lambda s: (2 + 5 * s) / (1 + 3 * s) + exp(-s), 3, mpf(5) / 3),
    "s^2/(1+s)^2        [g0=0, goo=1]": (lambda s: s ** 2 / (1 + s) ** 2, 0, 1),
}
for name, (g, g0, goo) in tests.items():
    row = [hatint(g, mpf(e)) for e in ("0.1", "0.01", "0.001")]
    print(f"  {name:36s}", "  ".join(f"{float(r):+.6f}" for r in row), f"   target {float(g0 - goo):+.6f}")
    assert abs(row[-1] - (g0 - goo)) < 2e-2 and abs(row[1] - (g0 - goo)) > abs(row[2] - (g0 - goo))

print("    exact: int dmu s/(s+Delta) = -(4pi)^eps Gamma(1+eps) Delta^-eps")
for e in ("0.3", "0.6"):
    e = mpf(e); D = mpf("2.7")
    direct = (4 * pi) ** e / gamma(-e) * quad(lambda s: s ** (-e) / (s + D), [0, 1, 10, 1000, 10**6, inf])
    exact = -(4 * pi) ** e * gamma(1 + e) * D ** (-e)
    print(f"    eps={float(e):.2f}: direct {float(direct):+.10f}  exact {float(exact):+.10f}"); assert abs(direct - exact) < 1e-8

print("(b) logarithmic growth: g = c1 ln(1+s/a) + b s/(1+s)  ->  -b - c1 (1/eps + ln 4pi - gamma_E - ln a)")
c1, a, b = mpf("0.7"), mpf("2.5"), mpf("1.3")
g = lambda s: c1 * log(1 + s / a) + b * s / (1 + s)
for e in ("0.01", "0.001"):
    e = mpf(e)
    val = hatint(g, e); pred = -b - c1 * (1 / e + log(4 * pi) - euler - log(a))
    print(f"    eps={float(e):.3f}: {float(val):+.6f}   prediction {float(pred):+.6f}"); assert abs(val - pred) < 20 * e

print("(c) hat-tensor reduction factor for non-integer n (4 -> D_bar = 2 to keep integrals convergent)")
def sphere(n): return 2 * pi ** (mpf(n) / 2) / gamma(mpf(n) / 2)
for n, j, a_ in ((mpf("1.5"), 1, 4), (mpf("0.5"), 2, 5), (mpf("2.5"), 1, 5)):
    Db = 2; d = Db + n; F = lambda l2: 1 / (l2 + 1) ** a_
    lhs = sphere(n) * sphere(Db) * quad(lambda r: quad(lambda q: r ** (n - 1 + 2 * j) * q ** (Db - 1) * F(r * r + q * q), [0, 1, inf]), [0, 1, inf])
    rhs = gamma(n / 2 + j) * gamma(d / 2) / (gamma(n / 2) * gamma(d / 2 + j)) * sphere(d) * quad(lambda l: l ** (d - 1 + 2 * j) * F(l * l), [0, 1, inf])
    print(f"    n={float(n)}, j={j}: lhs {float(lhs):.10f}  rhs {float(rhs):.10f}"); assert abs(lhs / rhs - 1) < 1e-8
print("ALL MEASURE-LEMMA CHECKS PASSED")
