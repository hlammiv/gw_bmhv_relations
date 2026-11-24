"""
Referee M3: own massless propagator integrals, numerical at given (complex) eps, mpmath.
Measure per loop: e^{eps gamma_E} d^d l/(i pi^{d/2});  D = -q^2;  -k^2 = 1;  d = 4 - 2 eps.
One loop:  G(x, y) = int 1/(D_l^x D_{l-k}^y).
Two loops (kite family): D1 = -l1^2, D2 = -l2^2, D3 = -(l1-k)^2, D4 = -(l2-k)^2, D5 = -(l1-l2)^2.
  F(a1..a5), integer indices of either sign.
  * a5 <= 0 or some a_i <= 0: nested bubbles with the tensor-bubble formula (Feynman parameters).
  * all > 0: triangle rule from d/dl1 . (l1 - l2), lowers a2, a4 or a5.
Indices that come out of an inner bubble are n + c*eps; they are carried as (n, c) pairs so that
"non-positive integer" is decided exactly.
"""
import mpmath as mp
from math import comb, factorial

mp.mp.dps = 40


class Ctx:
    def __init__(self, eps):
        self.eps = mp.mpc(eps)
        self.d = 4 - 2*self.eps
        self.h = self.d/2
        self.eg = mp.exp(self.eps*mp.euler)
        self.memo = {}

    def val(self, idx):
        n, c = idx
        return n + c*self.eps

    @staticmethod
    def nonpos_int(idx):
        n, c = idx
        return c == 0 and n <= 0

    def G(self, x, y):
        """x, y: (n, c) index pairs."""
        if self.nonpos_int(x) or self.nonpos_int(y):
            return mp.mpf(0)
        X, Y, h = self.val(x), self.val(y), self.h
        return (mp.gamma(X + Y - h)*mp.gamma(h - X)*mp.gamma(h - Y)
                / (mp.gamma(X)*mp.gamma(Y)*mp.gamma(self.d - X - Y)))*self.eg

    def bubble_terms(self, a, b, n):
        """int (l.v)^n / (D_l^a D_{l-q}^b), a, b positive integers:
        returns list of (m, coeff): term = coeff (q.v)^(n-2m) (v^2)^m (-q^2)^(h+m-a-b)."""
        if a <= 0 or b <= 0:
            return []
        h, d = self.h, self.d
        out = []
        for m in range(n//2 + 1):
            df = 1
            for t in range(1, 2*m, 2):
                df *= t
            c = (comb(n, 2*m)*df*mp.mpf(-1)**m/mp.mpf(2)**m
                 * mp.gamma(a + b - m - h)/(mp.gamma(a)*mp.gamma(b))
                 * mp.gamma(h + n - m - a)*mp.gamma(h + m - b)/mp.gamma(d + n - a - b))*self.eg
            out.append((m, c))
        return out

    def F(self, a):
        a = tuple(a)
        if a in self.memo:
            return self.memo[a]
        r = self._F(a)
        self.memo[a] = r
        return r

    def _F(self, a):
        a1, a2, a3, a4, a5 = a
        if a5 <= 0:
            return self._case5(a)
        if a1 <= 0:
            return self._case1(a)
        if a2 <= 0:
            return self.F((a2, a1, a4, a3, a5))
        if a3 <= 0:
            return self.F((a3, a4, a1, a2, a5))
        if a4 <= 0:
            return self.F((a4, a3, a2, a1, a5))
        # triangle rule
        den = self.d - a1 - a3 - 2*a5
        r = a1*(self.F((a1 + 1, a2, a3, a4, a5 - 1)) - self.F((a1 + 1, a2 - 1, a3, a4, a5)))
        r += a3*(self.F((a1, a2, a3 + 1, a4, a5 - 1)) - self.F((a1, a2, a3 + 1, a4 - 1, a5)))
        return r/den

    def _l2_kdot(self, s, m2, x2, y4):
        """int (k.l2)^s (-D2)^m2 / (D2^x2 D4^y4), k.l2 = (-D2 - 1 + D4)/2; x2,y4 (n,c)."""
        tot = mp.mpf(0)
        for u in range(s + 1):
            for w in range(s + 1 - u):
                v = s - u - w
                mult = factorial(s)//(factorial(u)*factorial(v)*factorial(w))
                coef = mult*mp.mpf(-1)**u*mp.mpf(-1)**v/mp.mpf(2)**s*mp.mpf(-1)**m2
                tot += coef*self.G((x2[0] - u - m2, x2[1]), (y4[0] - w, y4[1]))
        return tot

    def _case5(self, a):
        a1, a2, a3, a4, a5 = a
        n = -a5
        tot = mp.mpf(0)
        # D5 = D1 + D2 + 2 l1.l2
        for p in range(n + 1):
            for q in range(n + 1 - p):
                r = n - p - q
                mult = factorial(n)//(factorial(p)*factorial(q)*factorial(r))
                for m, c in self.bubble_terms(a1 - p, a3, r):
                    # (k.l2)^(r-2m) (l2^2)^m (-k^2)^.. ; l2^2 = -D2
                    tot += mult*2**r*c*self._l2_kdot(r - 2*m, m, (a2 - q, 0), (a4, 0))
        return tot

    def _case1(self, a):
        a1, a2, a3, a4, a5 = a
        n = -a1
        tot = mp.mpf(0)
        # l1 = k + t: D3 = -t^2, D5 = -(t-Q)^2, Q = l2 - k, -Q^2 = D4; D1 = D3 + 1 - 2 t.k
        for p in range(n + 1):
            for q in range(n + 1 - p):
                r = n - p - q
                mult = factorial(n)//(factorial(p)*factorial(q)*factorial(r))
                for m, c in self.bubble_terms(a3 - p, a5, r):
                    # (Q.k)^(r-2m) (k^2)^m D4^(h+m-(a3-p)-a5),  k^2 = -1
                    s = r - 2*m
                    e4 = (a3 - p + a5 - m - 2, 1)   # exponent subtracted: D4 index shift = -(h+m-a3+p-a5)
                    y4 = (a4 + e4[0], e4[1])
                    # (Q.k) = (-D2 + 1 + D4)/2
                    sub = mp.mpf(0)
                    for u in range(s + 1):
                        for w in range(s + 1 - u):
                            v = s - u - w
                            mm = factorial(s)//(factorial(u)*factorial(v)*factorial(w))
                            sub += mm*mp.mpf(-1)**u/mp.mpf(2)**s*self.G((a2 - u, 0), (y4[0] - w, y4[1]))
                    tot += mult*(-2)**r*c*mp.mpf(-1)**m*sub
        return tot


def taylor(fun, nlo, nhi, r=mp.mpf('0.05'), N=32):
    """Laurent coefficients c_nlo..c_nhi of fun(eps) by the trapezoidal Cauchy rule."""
    pts = [r*mp.expjpi(2*mp.mpf(j)/N + mp.mpf(1)/N) for j in range(N)]
    vals = [fun(z) for z in pts]
    return {n: mp.fsum(vals[j]*pts[j]**(-n) for j in range(N))/N for n in range(nlo, nhi + 1)}


if __name__ == "__main__":
    # checks: kite = 6 zeta3 + ..., symmetry, and an IBP-independent factorised value
    co = taylor(lambda z: Ctx(z).F((1, 1, 1, 1, 1)), -2, 2)
    print("F(1,1,1,1,1):", {n: mp.nstr(mp.re(v), 25) for n, v in co.items()})
    print("6 zeta3 =", mp.nstr(6*mp.zeta(3), 25), "; e^1 known (MSbar): 9 zeta4 =", mp.nstr(9*mp.zeta(4), 25))
    c = Ctx(mp.mpf('0.137'))
    print("symmetry F(2,1,1,1,1) vs F(1,2,1,1,1) vs F(1,1,2,1,1):", mp.nstr(c.F((2, 1, 1, 1, 1)), 20),
          mp.nstr(c.F((1, 2, 1, 1, 1)), 20), mp.nstr(c.F((1, 1, 1, 2, 1)), 20))
    # case1 vs direct: F(0,1,1,1,1) is G(1,1)*G(1,1+eps) (insertion): l1 loop lines D3,D5 -> bubble in (l2-k)
    gx = c.G((1, 0), (1, 0))
    print("F(0,1,1,1,1) =", mp.nstr(c.F((0, 1, 1, 1, 1)), 20), " expected G(1,1) G(1,eps+1) =",
          mp.nstr(gx*c.G((1, 0), (-1, 1)) if False else gx*c.G((1, 0), (-1 + 2, 1)), 20))
    # F(1,1,1,1,0) = G(1,1)^2
    print("F(1,1,1,1,0) =", mp.nstr(c.F((1, 1, 1, 1, 0)), 20), " G^2 =", mp.nstr(gx**2, 20))
    # numerator check: F(1,1,1,1,-1) via D5 = D1+D2+2l1.l2 ; direct: l1.l2 bubble -> (k.l1)(k.l2)/k^2 * ...
    print("F(1,1,1,1,-1) =", mp.nstr(c.F((1, 1, 1, 1, -1)), 20))
    print("F(-1,1,1,1,1) =", mp.nstr(c.F((-1, 1, 1, 1, 1)), 20), " F(1,1,-1,1,1) =", mp.nstr(c.F((1, 1, -1, 1, 1)), 20))
