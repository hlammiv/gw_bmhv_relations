"""
Referee M3: independent outer kernel I_0(j) (numerical Laurent coefficients, mpmath).
Open line gamma^a S(p-k) gamma^b P_R, two Feynman photons, blob eps^{a b mu s} k_s (-k^2)^{-j e}.
khat part of S odd in khat -> drops (p four-dimensional).  4D identity:
gbar^a gbar^r gbar^b eps_{a b mu s} k^s (p-k)_r  propto  [(p-k)_mu kbarslash - (p-k).kbar gbar_mu] g5.
int k^r k^s f = A g^{rs} + B p^r p^s (d-dim), bar projection:  kbar^mu kbarslash -> A gbar^mu + B p^mu pslash,
kbar^2 -> 4A + B p^2.  Gauge parts vanish (k_a eps^{a...}k = 0).
x = C [3A - B + T1],  y = -C (T1 - B)  (p^2 = -1),  C fixed by y(j=2)|_{e^0} = -1.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from ints import taylor
mp.mp.dps = 40


def G(e, a, b, ai=False, bi=False):
    d = 4 - 2*e
    if bi and b <= 0:
        return mp.mpf(0)
    return (mp.gamma(a + b - d/2)*mp.gamma(d/2 - a)*mp.gamma(d/2 - b)
            / (mp.gamma(a)*mp.gamma(b)*mp.gamma(d - a - b)))*mp.exp(e*mp.euler)


def xy(e, j):
    d = 4 - 2*e
    a = 2 + j*e
    I = lambda x, y: G(e, x, y, bi=True)
    pk = (-I(a, 1) - I(a - 1, 1) + I(a, 0))/2
    T1 = -pk
    gtr = -I(a - 1, 1)
    pk2 = (I(a, 1) + I(a - 2, 1) + I(a, -1) + 2*I(a - 1, 1) - 2*I(a, 0) - 2*I(a - 1, 0))/4
    # d A - B = gtr ; -A + B = pk2
    A = (gtr + pk2)/(d - 1)
    B = pk2 + A
    return 3*A - B + T1, -(T1 - B)


if __name__ == "__main__":
    C = None
    out = {}
    for j in (2, 1):
        cx = taylor(lambda z: xy(z, j)[0], -1, 1)
        cy = taylor(lambda z: xy(z, j)[1], -1, 1)
        if C is None:
            C = -1/mp.re(cy[0])
        print("I0(%d):  x:" % j, [mp.nstr(mp.re(C*cx[n]), 15) for n in (-1, 0, 1)],
              "  y:", [mp.nstr(mp.re(C*cy[n]), 15) for n in (-1, 0, 1)])
        print("        x_1 - pi^2 coefficient check: x_1 =", mp.nstr(mp.re(C*cx[1]), 20))
    print("C =", C)
    print("claimed: I0(1) x = -3/(4e) - 7/8 + e(-65/16 + pi^2/16), y = -1 - 5e/2;"
          " I0(2) x = -1/(2e) - 1/2 + e(-5 + pi^2/24), y = -1 - 3e")
    print("pi^2/16 - 65/16 =", mp.nstr(mp.pi**2/16 - mp.mpf(65)/16, 15), "; pi^2/24 - 5 =", mp.nstr(mp.pi**2/24 - 5, 15))
