"""Referee assembly of the three-loop Y^2 TrY^5 vertex at q=0 (BMHV), from the referee's own
blob (blob.py, covariant Weingarten method) and own outer loop (vertex.py)."""
import pickle, os, time
import sympy as sp
from blob import triangle, two_loop
from vertex import outer
from ref_engine import ser_expr, vadd, vscale, FLD, e

t0 = time.time()
es, us, xi = sp.Symbol('e'), sp.Symbol('u'), sp.Symbol('xi')
K, Q = triangle()
J = vadd(vscale(K, FLD(-3)), vscale(Q, FLD(-1)))
print("K =", sp.collect(ser_expr(K, 1, 1), es))
print("J =", sp.collect(ser_expr(J, 1, 1), es))
if os.path.exists("blob2.txt"):
    raw = eval(open("blob2.txt").read())
    D = {p: {k: FLD.from_expr(sp.sympify(v)) for k, v in raw[p]} for p in raw}
else:
    D = {p: two_loop(p, verbose=False) for p in ("F", "G")}
    open("blob2.txt", "w").write(repr({p: [(k, str(v.as_expr())) for k, v in D[p].items()] for p in D}))
for p in ("F", "G"):
    s = ser_expr(D[p], 1, 2)
    print("D_%s(e,u) =" % p, sp.collect(s, es))
# finiteness of the subrenormalised blob, coefficientwise in u
Ds = {p: ser_expr(D[p], 0, 2) for p in D}
Ks, Js = ser_expr(K, 1, 1), ser_expr(J, 2, 1)
Cs = sp.expand(xi*Js/es - (5 + xi)/6*(3*Ks + Js))
Dtot = sp.expand(Ds["F"] + (1 - xi)*Ds["G"])
print("blob pole D+C:", sp.factor(sp.expand(Dtot + Cs).coeff(es, -1)))
print("blob O(1) at u=0 (Adler-Bardeen zero):", sp.factor(sp.expand(Dtot + Cs).coeff(es, 0).subs(us, 0)))

pieces = {
    "X2_F": outer(D["F"], 2),
    "X2_G": outer(D["G"], 2),
    "X1_J": outer(vscale(J, 1/FLD(e)), 1),
    "X1_K": outer(vadd(vscale(K, FLD(3)), J), 1),
}
S = {}
for k, (x, y) in pieces.items():
    nl = 3 if k.startswith("X2") else 2
    S[k] = (ser_expr(x, 0, nl), ser_expr(y, 0, nl))
    print(k, " x =", S[k][0], "   y =", S[k][1])
cf = (5 + xi)/6
X2 = S["X2_F"][0] + (1 - xi)*S["X2_G"][0]
X1 = xi*S["X1_J"][0] - cf*S["X1_K"][0]
tot = sp.expand(X2 + X1)
toty = sp.expand(S["X2_F"][1] + (1 - xi)*S["X2_G"][1] + xi*S["X1_J"][1] - cf*S["X1_K"][1])
c = lambda f, n: sp.factor(sp.expand(f).coeff(es, n))
print("x: 1/e^2:", c(tot, -2), "  1/e:", c(tot, -1))
print("x finite:", sp.collect(sp.expand(c(tot, 0)), sp.zeta(3)))
print("x finite at xi=1:", sp.nsimplify(sp.expand(c(tot, 0).subs(xi, 1))))
print("d x_fin/d xi:", sp.expand(sp.diff(c(tot, 0), xi)))
print("x finite at xi=0:", sp.expand(c(tot, 0).subs(xi, 0)), " xi=3:", sp.expand(c(tot, 0).subs(xi, 3)))
print("y:", sp.factor(toty))
print("L coefficient -(3 Res X2 + 2 Res X1):", sp.factor(-3*c(X2, -1) - 2*c(X1, -1)))
print("pole - Pole[X1]/3:", sp.simplify(c(tot, -1) - c(X1, -1)/3))
author = sp.Rational(-4081, 1200) + sp.Rational(929, 800)*xi + (181 - 6*xi)/sp.Integer(25)*sp.zeta(3)
print("difference to author's x_fin:", sp.simplify(c(tot, 0) - author), "; pole diff:",
      sp.simplify(c(tot, -1) - 5*(4 - xi)/sp.Integer(24)))
# decomposition of the pole: u^0 part of C vs u-dependent part
for n in range(0, 4):
    xn, yn = outer({(): FLD(1)*FLD(sp.Symbol('u'))**n if False else None} if False else {(): FLD.from_expr(us**n)}, 1)
    print("outer(u^%d, j=1): x =" % n, ser_expr(xn, 0, 1), "  y =", ser_expr(yn, 0, 1))
    xn, yn = outer({(): FLD.from_expr(us**n)}, 2)
    print("outer(u^%d, j=2): x =" % n, ser_expr(xn, 0, 1), "  y =", ser_expr(yn, 0, 1))
print("time %.0fs" % (time.time() - t0))
