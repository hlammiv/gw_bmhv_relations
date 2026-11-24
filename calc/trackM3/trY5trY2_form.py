"""
Item 1a with FORM/Forcer (independent of run_dressed.py's integrals and Dirac/hat algebra):
Tr Y^5 Tr Y^2 at three loops, (k,-k,0), u = 0, general xi.  The Pi_R-dressed photon weights of
dressed.weights() (pieces coef * rhat^b / D5^m, kind 'b' = bubble x I0 D5^-e, 'c' = photon c.t.)
on the two-loop TrY^5 orderings (gen3, L=2); Forcer's ex(p) = e G(1,1) (p^2)^-e (checked on G(1,1+e)
and the kite), so I0 D5^-e -> ex/e.  Plus X1 = -c_kin (3K+J) + 3 c_vert K (two-loop Y^2 TrY^2 c.t.).
K_2-normalisation: K = -FORM/12 (L = 2 calibration).
"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import gen3, dressed, sympy as sp
ep, xi = sp.symbols('ep xi')
gw = {"F": 1, "G0": 1, "G1": 1 - xi, "G2": (1 - xi)**2}
W = dressed.weights()
cache = os.path.join(gen3.WORK, "y52.json")
done = json.load(open(cache)) if os.path.exists(cache) else {}
byj = {2: 0, 3: 0}
for name, pieces in W.items():
    part = ("F",) if name == "F" else ("G",)
    for ip, (co, b, m, kind) in enumerate(pieces):
        tot = 0
        for i, o in enumerate(gen3.orderings(2)):
            key = "%s_%d_%d" % (name, ip, i)
            if key not in done:
                num = "h22^%d" % b if b else "1"
                r = gen3.run(2, o, [part], "y52_" + key, depth=5, phov=(num, m, kind == 'b'))
                done[key] = str(r[part])
                json.dump(done, open(cache, "w"))
            tot += sp.sympify(done[key])
        c = sp.sympify(str(co.as_expr())).subs(sp.Symbol('e'), ep)
        if kind == 'b':
            c = c/ep
        byj[3 if kind == 'b' else 2] += sp.expand(gw[name]*c*(-tot/12))
    print("done", name, flush=True)
K = sp.Rational(4, 3) + sp.Rational(26, 9)*ep + ep**2*(sp.Rational(160, 27) - 2*sp.Symbol('z2')/3)
J = sp.Rational(4, 3)*ep + sp.Rational(26, 9)*ep**2
c_inv = -(24*xi**2 - 3*xi - 1)/(180*ep)
c_kin = c_inv + (153 + 4*xi + 3*xi**2)/(720*ep) + (471*xi**2 - 92*xi + 1221)/43200
X1 = -c_kin*(3*K + J) + 3*c_inv*K
tr = lambda x: sp.expand(sp.series(sp.expand(x), ep, 0, 1).removeO())
X3, X2, X1 = tr(byj[3]), tr(byj[2]), tr(X1)
for nm, X in (("X3 (bubble)", X3), ("X2 (photon c.t.)", X2), ("X1 (fermion 2-loop c.t.)", X1)):
    print(nm, ":", [sp.factor(X.coeff(ep, n)) for n in (-3, -2, -1)], " e^0:", sp.collect(X.coeff(ep, 0), xi))
Kt = sp.expand(X1 + X2 + X3)
for n in (-3, -2, -1, 0):
    print("K3[TrY^5 TrY^2] ep^%d:" % n, sp.factor(Kt.coeff(ep, n)))
print("L/ep:", sp.factor(-(3*X3.coeff(ep, -2) + 2*X2.coeff(ep, -2) + X1.coeff(ep, -2))),
      " L:", sp.factor(-(3*X3.coeff(ep, -1) + 2*X2.coeff(ep, -1) + X1.coeff(ep, -1))),
      " L^2:", sp.factor((9*X3.coeff(ep, -2) + 4*X2.coeff(ep, -2) + X1.coeff(ep, -2))/2))
