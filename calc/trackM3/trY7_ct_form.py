"""
Item 1b, counterterm side with the FORM/Forcer pipeline (gen3.py), and the total K3[Tr Y^7].
  X2 = 5 c_v D2 - c_k (5 D2 + J2),   J2 = sum over the 5 propagators of D2 with qhat^2/D_q
  X1 = 3 c_v^2 K - 3 c_v c_k (3K+J) + c_k^2 (6K + 4J + J11 + J2d) - c4_k (3K+J) + 3 c4_v K
  K3 = X3 + X2 + X1, X3 = genuine graphs (trY7_genuine.py).
Units: coefficient of -a^3 e TrY^7 eps kbar, -k^2 = 1, u = 0; K_L = (-1)^(L-1) FORM/12.
"""
import os, sys, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import gen3, sympy as sp
ep, xi = sp.symbols('ep xi')
z3 = sp.Symbol('z3')


def blob(L, ins_list, parts, tag):
    tot = {pt: 0 for pt in parts}
    for i, o in enumerate(gen3.orderings(L)):
        n = len(o)
        for j, ins in enumerate(ins_list(n)):
            r = gen3.run(L, o, parts, "%s_%d_%d" % (tag, i, j), depth=L + 2, ins=ins)
            for pt, v in r.items():
                tot[pt] += v
    return {pt: sp.expand((-1)**(L - 1)*v/12) for pt, v in tot.items()}


one = lambda n: [{}]
single = lambda n: [{i: 1} for i in range(1, n + 1)]
pairs = lambda n: [{a: 1, b: 1} for a, b in itertools.combinations(range(1, n + 1), 2)]
double = lambda n: [{i: 2} for i in range(1, n + 1)]

K = blob(1, one, [()], "c1K")[()]
J = blob(1, single, [()], "c1J")[()]
J11 = blob(1, pairs, [()], "c1J11")[()]
J2d = blob(1, double, [()], "c1J2d")[()]
D = blob(2, one, [("F",), ("G",)], "c2D")
Jb = blob(2, single, [("F",), ("G",)], "c2J")
D2 = D[("F",)] + (1 - xi)*D[("G",)]
J2 = Jb[("F",)] + (1 - xi)*Jb[("G",)]
for nm, v in (("K", K), ("J", J), ("J11", J11), ("J2d", J2d), ("D2", D2), ("J2", J2)):
    print(nm, "=", sp.collect(v, ep))
print("checks vs calc/trackM2 at u=0: K = 4/3 + 26/9 ep, J = 4/3 ep + O(ep^2); D2 = 8/3 + 2/3(1-xi) + O(ep)")
cv = -xi/ep
ck = cv + (5 + xi)/6
c4v = xi**2/(2*ep**2) + (9*(1 + xi) - xi**2)/(12*ep)
c4k = c4v - xi*(17 + 3*xi)/(24*ep) - (3*xi**2 + 519*xi + 4558)/1440


def tr(x):
    return sp.expand(sp.series(sp.expand(x), ep, 0, 1).removeO())


X2 = tr(5*cv*D2 - ck*(5*D2 + J2))
X1 = tr(3*cv**2*K - 3*cv*ck*(3*K + J) + ck**2*(6*K + 4*J + J11 + J2d) - c4k*(3*K + J) + 3*c4v*K)
X3 = sp.sympify(json.load(open(os.path.join(gen3.WORK, "X3.json"))))
for nm, X in (("X3 (genuine)", X3), ("X2", X2), ("X1", X1)):
    print(nm, ":", [sp.factor(X.coeff(ep, n)) for n in (-3, -2, -1)], " e^0:", sp.collect(X.coeff(ep, 0), xi))
print("locality checks: X1^(-2) =", sp.factor(X1.coeff(ep, -2)), " X2^(-2) =", sp.factor(X2.coeff(ep, -2)),
      " X2^(-1)+2X1^(-1) =", sp.factor(X2.coeff(ep, -1) + 2*X1.coeff(ep, -1)),
      " X3^(-1)-X1^(-1) =", sp.factor(X3.coeff(ep, -1) - X1.coeff(ep, -1)))
Ktot = sp.expand(X1 + X2 + X3)
for n in (-3, -2, -1, 0):
    print("K3[TrY^7] ep^%d:" % n, sp.factor(Ktot.coeff(ep, n)))
for p in range(3):
    print("   L-coefficients (xi^%d): L/ep %s, L %s" % (p,
          sp.factor(sp.expand(-(3*X3.coeff(ep, -2) + 2*X2.coeff(ep, -2) + X1.coeff(ep, -2))).coeff(xi, p)),
          sp.factor(sp.expand(-(3*X3.coeff(ep, -1) + 2*X2.coeff(ep, -1) + X1.coeff(ep, -1))).coeff(xi, p))))
