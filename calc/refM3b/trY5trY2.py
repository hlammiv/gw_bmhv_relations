"""
Referee: K3[TrY^5 TrY^2] at general xi with the referee pipeline.
Dressed internal photon in EUCLIDEAN form (derived in the report from the Feynman rules):
   weight = (P X P)/D^2 contracted with gbar's,  P = delta - c r r / D, c = 1 - xi,
   X = -B + CT,   B = Gr/(d-1) [(2-d) rb rb + gbar (d/2 rb^2 + rh^2)],  Gr = G(1,1) D^-e = ex/e
   CT = (2/(3e)) (rb^2 gbar - rb rb) + (1/(3e)) rh^2 gbar + (1/3) rb^2 gbar   [S_sct^1, S_fct^1]
   rh^2 = D - rb^2.
 gbar piece -> photon-0 part 'F' (g_(al0)..g_(al0)), rb rb piece -> part 'G' (rbslash..rbslash).
 X3 = bubble graphs ((-k^2)^-3e), X2 = photon-counterterm graphs ((-k^2)^-2e), X1 from trY7_ct.py.
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mypipe as M, sympy as sp
ep, xi = M.ep, M.xi
C = sp.Rational(1, 6)
rb, Gr, u = sp.symbols('rb Gr u')   # u = 1/D
D = 1 / u
d = 4 - 2 * ep
c = 1 - xi
rh = D - rb
x1 = -Gr * (2 - d) / (d - 1) - sp.Rational(2, 3) / ep
x2 = -Gr * (d / 2 * rb + rh) / (d - 1) + (2 * rb + rh) / (3 * ep) + rb / 3
W = {"F": sp.expand(x2 / D**2),
     "G": sp.expand((x1 - 2 * c * (x1 * rb + x2) / D + c**2 * (x1 * rb**2 + x2 * rb) / D**2) / D**2)}
cache = {}
X = {3: 0, 2: 0}
diags = M.diagrams(2)
for part, w in W.items():
    pol = sp.Poly(w, rb, Gr, u)
    for (b, g, m), co in pol.terms():
        assert m >= 1 and not co.has(u), (b, g, m, co)
        key = (part, b, g, m)
        tot = 0
        for i, s in enumerate(diags):
            tag = "y52_%s_b%d_g%d_m%d_%d" % (part, b, g, m, i)
            phw = {part: ("(lb2.lb2)^%d/{r}.{r}^%d" % (b, m))}
            r = M.run(2, s, tag, 4 if g else 3, [(part,)], phw=phw, exins=bool(g))
            tot += r[(part,)]
        coef = co / ep if g else co        # Gr = ex/e
        X[3 if g else 2] += sp.expand(coef * C * tot)
    print("done", part, flush=True)
tr = lambda x: sp.expand(sp.series(sp.expand(x), ep, 0, 1).removeO())
X3, X2 = tr(X[3]), tr(X[2])
X1 = sp.sympify(json.load(open(os.path.join(M.WORK, "ct_results.json")))["Y1"])
for nm, Xv in (("X3 (bubble)", X3), ("X2 (photon c.t.)", X2), ("X1 (2-loop fermion c.t.)", X1)):
    print(nm, ": poles", [sp.factor(Xv.coeff(ep, n)) for n in (-3, -2, -1)], " e^0:", sp.collect(Xv.coeff(ep, 0), xi))
T = sp.expand(X1 + X2 + X3)
print("K3[TrY^5 TrY^2] by order:", [sp.factor(T.coeff(ep, n)) for n in (-3, -2, -1, 0)])
print("log terms: L/e", sp.factor(-(3 * X3.coeff(ep, -2) + 2 * X2.coeff(ep, -2) + X1.coeff(ep, -2))),
      " L", sp.factor(-(3 * X3.coeff(ep, -1) + 2 * X2.coeff(ep, -1) + X1.coeff(ep, -1))))
