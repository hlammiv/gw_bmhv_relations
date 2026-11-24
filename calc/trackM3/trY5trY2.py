"""
Item 1a: Tr Y^5 Tr Y^2 part of the three-loop three-photon function at (k,-k,0), u = 0, general xi.
  K3 = sum_{dressed pieces} w(xi) X  +  C2,      (coefficient of -a^3 e TrY^5 TrY^2 eps kbar)
  C2 = -c_kin (3K + J) + 3 c_vert K   (two-loop Y^2 TrY^2 fermion counterterms in the triangle),
with c_kin, c_vert from fermion2.py (identical to Paper II, Eqs. Ssct_2-Loop, Sfct_2-Loop).
Adler-Bardeen / Paper II (three-loop AAc breaking "prop. Tr Y^3 = 0") predict K3 = 0 at O(e^0).
Scalings: bubble pieces (-k^2)^(-3e), photon-counterterm pieces (-k^2)^(-2e), C2 (-k^2)^(-e).
"""
import os
import sys
import pickle
import time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common
from common import FLD, val_ser, master_series, Ser, identify, at_u0
import mpmath as mp
import sympy as sp
import triangle
from engine import series_of

mp.mp.dps = 40
es, xi = sp.symbols('e xi')
t0 = time.time()
raw = pickle.load(open(os.path.join(HERE, "dressed_vals.pkl"), "rb"))
res = {k: {kk: FLD.from_expr(sp.sympify(vv)) for kk, vv in v.items()} for k, v in raw.items()}
M = master_series(order=8, dps=40)
print("master F(1,1,1,1;1+e) = ", [mp.nstr(M.coef(n), 12) for n in range(4)], "...")
HI = 1
S = {k: val_ser(v, HI, M) for k, v in res.items()}
gw = {"F": 1, "G0": 1, "G1": 1 - xi, "G2": (1 - xi)**2}

# one-loop triangle at u = 0 (exact) and the counterterm insertion
Kv, Jv = triangle.compute()
K = sp.expand(series_of(at_u0(Kv), 4))
J = sp.expand(series_of(at_u0(Jv), 4))
c_inv = -(24*xi**2 - 3*xi - 1)/(180*es)
c_kin = c_inv + (153 + 4*xi + 3*xi**2)/(720*es) + (471*xi**2 - 92*xi + 1221)/43200
c_vert = c_inv
C2 = sp.expand(sp.series(-c_kin*(3*K + J) + 3*c_vert*K, es, 0, HI + 1).removeO())


def num(x):
    return mp.mpf(sp.N(x, 50))


# total as polynomial in xi: coefficient lists per e-power
tot = {}       # (e power, xi power) -> mpf
byj = {1: {}, 2: {}, 3: {}}
for (name, kind), s in S.items():
    pw = sp.Poly(sp.expand(gw[name]), xi)
    j = 3 if kind == 'b' else 2
    for (p,), c in pw.terms():
        for n in range(-3, HI + 1):
            if s.lo <= n <= s.hi:
                v = s.coef(n)*num(c)
                tot[(n, p)] = tot.get((n, p), 0) + v
                byj[j][(n, p)] = byj[j].get((n, p), 0) + v
for n in range(-3, HI + 1):
    cn = sp.Poly(sp.expand(C2.coeff(es, n)), xi)
    for (p,), c in cn.terms():
        tot[(n, p)] = tot.get((n, p), 0) + num(c)
        byj[1][(n, p)] = byj[1].get((n, p), 0) + num(c)

print("\nK3[TrY^5 TrY^2] at -k^2 = 1, coefficient of e^n xi^p (numerical, 40 digits):")
for n in range(-3, 1):
    for p in range(0, 3):
        v = tot.get((n, p), mp.mpf(0))
        print("  e^%d xi^%d : %s" % (n, p, mp.nstr(v, 25)))
# log check: K3(k) = sum_j X_j (-k^2)^{-j e};  L-coefficients at e^-1 and e^0
print("\nL-dependence (must vanish): coefficients of L/e, L, L^2 at each xi power")
for p in range(0, 3):
    def X(j, n):
        return byj[j].get((n, p), mp.mpf(0))
    Le1 = -sum(j*X(j, -2) for j in (1, 2, 3))
    L0 = -sum(j*X(j, -1) for j in (1, 2, 3))
    L2 = sum(j*j*X(j, -2) for j in (1, 2, 3))/2
    print("  xi^%d: L/e %s   L %s   L^2 %s" % (p, mp.nstr(Le1, 8), mp.nstr(L0, 8), mp.nstr(L2, 8)))
print("\npieces at e^0 (xi^0, xi^1, xi^2) by scaling j:")
for j in (3, 2, 1):
    print("  j=%d:" % j, [mp.nstr(byj[j].get((0, p), 0), 15) for p in range(3)],
          " poles e^-1:", [mp.nstr(byj[j].get((-1, p), 0), 12) for p in range(3)],
          " e^-2:", [mp.nstr(byj[j].get((-2, p), 0), 12) for p in range(3)])
for p in range(3):
    v = tot.get((0, p), mp.mpf(0))
    print("finite xi^%d coefficient identified:" % p, identify(v, names=("1", "z3", "pi2", "pi4", "z5"), tol=mp.mpf(10)**-30) if abs(v) > 1e-30 else "0 (|v| < 1e-30)")
print("time %.0fs" % (time.time() - t0))
