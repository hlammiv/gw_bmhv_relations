"""
Three-loop Y^2 TrY^5 fermion-photon vertex at zero photon momentum in BMHV.
  i Gamma^mu(p,p,0) = i a^3 e Y^2 TrY^5 [x gbar^mu + y pbar^mu pbarslash/pbar^2] P_R
  = outer loop over the renormalized two-loop three-photon blob at (k,-k,0):
    R(k) = D(e,u)(-k^2)^{-2e}          (two-loop diagrams, twoloop.py)
         + C(e,u)(-k^2)^{-e},  C = (xi/e) J - c_f (3K + J),  c_f=(5+xi)/6  (one-loop counterterm graphs)
x = X2 + X1 with X_j the outer integral of the j-loop-scaling piece at -p^2=1.  The overall
three-loop divergence is then removed by minimal subtraction (MSbar, e^{e gamma_E} per loop).
Log check: x(p) = sum_j (-p^2)^{-(j+1)e} X_j, so coefficient of L=ln(-p^2) is -sum (j+1) Res X_j.
Also prints the decomposition used in the note.
"""
import sympy as sp, time
import triangle, twoloop
from outer import outer, split_u
from bm import series_of, vadd, vscale, FLD, EPS

xi = sp.Symbol('xi'); es = sp.Symbol('e')
t0 = time.time()
Kv, Jv = triangle.compute()
D = twoloop.compute(verbose=False)
print("subdiagrams done %.0fs" % (time.time() - t0), flush=True)

def ser(v, o=0):
    return sp.expand(series_of(v, o))

parts = {}
parts["X2_F"] = outer(split_u(D["F"]), 2)
parts["X2_G"] = outer(split_u(D["G"]), 2)
parts["X1_J"] = outer(split_u(vscale(Jv, 1/EPS)), 1)
parts["X1_K"] = outer(split_u(vadd(vscale(Kv, 3), Jv)), 1)
S = {k: (ser(v[0]), ser(v[1])) for k, v in parts.items()}
for k, (x, y) in S.items():
    print(k, " x =", x, "   y =", y)
cf = (5 + xi)/6
X2x = S["X2_F"][0] + (1 - xi)*S["X2_G"][0]
X1x = xi*S["X1_J"][0] - cf*S["X1_K"][0]
X2y = S["X2_F"][1] + (1 - xi)*S["X2_G"][1]
X1y = xi*S["X1_J"][1] - cf*S["X1_K"][1]
tot = sp.expand(X2x + X1x); toty = sp.expand(X2y + X1y)
res = lambda f, n: sp.factor(sp.expand(f).coeff(es, n))
print("x pole (1/e):", res(tot, -1), "  1/e^2:", res(tot, -2))
print("x finite (MSbar):", sp.collect(res(tot, 0), sp.zeta(3)))
print("x finite at xi=1:", sp.nsimplify(res(tot, 0).subs(xi, 1)), "=", sp.N(res(tot, 0).subs(xi, 1)))
print("y total:", sp.factor(toty))
print("L coefficient:", sp.factor(-3*res(X2x, -1) - 2*res(X1x, -1)))
print("check pole = Pole[X1]/3:", sp.simplify(res(tot, -1) - res(X1x, -1)/3))
print("Paper II (xi=1): pole 5/8, finite -(215/96-7 zeta3) =", sp.N(-(sp.Rational(215, 96) - 7*sp.zeta(3))))
print("time %.0fs" % (time.time() - t0))
