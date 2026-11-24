"""Referee J3, check 2: 2D two-point j* = j_BMHV - j_F by direct DR (d = 2 - 2 eps), same method as r1.
gamma_1 = s1, gamma_2 = s2, g5 = -i g1 g2 = s3; khat-slash -> kappa*g5.  Units 1/(4 pi).
<lbar^{2j}-tensor (lhat^2)^n> = sym(delta^j)/2^j * Gamma(n-eps)/Gamma(-eps) * (l^2)^{j+n};
radial factor -> Gamma(N-m-1+eps)/Gamma(N) / (4 pi).
"""
from math import factorial
from sympy import symbols, Matrix, eye, I, Rational, expand, Poly, simplify, factor

l0, l1, kap, x, p0, p1, yR, yL = symbols('l0 l1 kap x p0 p1 yR yL')
g = [Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]])]
g5 = -I * g[0] * g[1]
assert g5 == Matrix([[1, 0], [0, -1]])
assert (g5 * g[0] * g[1]).trace() == 2 * I
PR = (eye(2) + g5) / 2; PL = (eye(2) - g5) / 2
Q = yR * PR + yL * PL
p = [p0, p1]
def sl(v): return v[0] * g[0] + v[1] * g[1]
def dfact(n):
    o = 1
    while n > 1: o *= n; n -= 2
    return o
# routing: tr[g_mu Q0 ks(k+p) g_nu QL ks(k)], Feynman x on (k+p)^2: l = k + x p, Delta = x(1-x)p^2
Delta = x * (1 - x) * (p0 ** 2 + p1 ** 2)
lv = [l0, l1]
k1 = sl([lv[a] - x * p[a] + p[a] for a in range(2)]) + kap * g5
k2 = sl([lv[a] - x * p[a] for a in range(2)]) + kap * g5
N = 2
res = {}
for mu in range(2):
    for nu in range(2):
        num = 0
        for Q0, QL, s in [(Q, Q, 1), (yR * PR, yR * eye(2), -1), (yL * PL, yL * eye(2), -1)]:
            num += s * (g[mu] * Q0 * k1 * g[nu] * QL * k2).trace()
        num = expand(num)
        P = Poly(num, l0, l1, kap)
        out = 0
        for (a0, a1, ke), c in P.terms():
            if ke % 2 or a0 % 2 or a1 % 2: continue
            n = ke // 2; j = (a0 + a1) // 2; m = j + n
            assert n >= 1, 'kappa^0 term survives'
            Mx = N - m - 1
            if Mx > 0: continue
            w = dfact(a0 - 1) * dfact(a1 - 1)
            coef = Rational(-w * factorial(n - 1) * (-1) ** (-Mx), 2 ** j * factorial(-Mx))
            out += c * coef * Delta ** (-Mx)
        # Feynman Gamma(N) cancels 1/Gamma(N); integrate x
        from sympy import integrate
        out = integrate(expand(out), (x, 0, 1))
        res[(mu, nu)] = factor(simplify(out * (-1) ** 2))   # (-1)^{r+1}, r=1
        print(mu, nu, res[(mu, nu)])
eps = {(0, 1): 1, (1, 0): -1, (0, 0): 0, (1, 1): 0}
ok = all(simplify(res[k] - (-(yR - yL) ** 2 * (1 if k[0] == k[1] else 0) + I * (yR ** 2 - yL ** 2) * eps[k])) == 0 for k in res)
print('[PASS]' if ok else '[FAIL]', '2D: K* = -(yR-yL)^2 delta + i (yR^2-yL^2) eps  (units 1/4pi)')
