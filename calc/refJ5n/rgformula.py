"""Own derivation of b2B-b2N for a_N = a exp(2 z_g), z_g = c1 a + c2(xi) a^2, two-coupling chain rule."""
import sympy as sp
a, xi, CA, C2, S2 = sp.symbols('a xi CA C2 S2')
b0, b1B, b2B, b1N, b2N, c1 = sp.symbols('b0 b1B b2B b1N b2N c1')
c2 = sp.Function('c2')(xi)
g1 = sp.Symbol('g1')       # gamma_T^(1): beta_xi = -xi*g1*a + O(a^2)
aN = a*sp.exp(2*(c1*a + c2*a**2))
betaB = -2*a**2*(b0 + b1B*a + b2B*a**2)
betaxi = -xi*g1*a
lhs = sp.diff(aN, a)*betaB + sp.diff(aN, xi)*betaxi
rhs = -2*aN**2*(b0 + b1N*aN + b2N*aN**2)
d = sp.expand(sp.series(lhs - rhs, a, 0, 5).removeO())
s1 = sp.solve(d.coeff(a, 3), b1N)[0]
s2 = sp.solve(d.coeff(a, 4).subs(b1N, s1), b2N)[0]
print('b1N =', s1)
diff = sp.expand(b2B - s2)
print('b2B - b2N =', diff)
# insert values: gamma_G^(1) = g1/2 ; b0 = 11/3 CA - 2/3 S2 ; b1 S2 parts
A1, B1, A2, B2 = sp.symbols('A1 B1 A2 B2')
vals = {b0: sp.Rational(11,3)*CA - sp.Rational(2,3)*S2, b1B: -sp.Rational(10,3)*CA*S2 - 2*C2*S2,
        g1: CA*xi - sp.Rational(13,3)*CA + sp.Rational(4,3)*S2, c1: -sp.Rational(5,12)*S2}
c2v = -(431*xi + 3269)/sp.Integer(3456)*CA*S2 + (167*xi - 245)/sp.Integer(864)*C2*S2 + sp.Rational(25,144)*S2**2
e = sp.expand(diff.subs(sp.Derivative(c2, xi), sp.diff(c2v, xi)).subs(c2, c2v).subs(vals))
P = sp.Poly(e, CA, C2, S2).as_dict()
for m, v in sorted(P.items()):
    print(m, sp.factor(v))
