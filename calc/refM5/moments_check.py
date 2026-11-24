"""refM5: Monte-Carlo check of the own moment formulas of two_loop.py at integer dimension
(ep = -2: N' = d-2 = 6 with a rank-2 projector; D' = d-1 = 7 unit sphere)."""
import numpy as np, sympy as sp
import two_loop as T
rng = np.random.default_rng(1)
ep = T.ep
Np, r, Dp = 6, 2, 7
beta = r*(Np - r)/(Np*(Np - 1)*(Np + 2)); alpha = r/Np - (Np + 1)*beta
t1, t2 = rng.normal(size=Np), rng.normal(size=Np)
S = np.array([[t1@t1, t1@t2], [t2@t2, t2@t2]]); S11, S12, S22 = t1@t1, t1@t2, t2@t2
M = 400000
acc = np.zeros(7)
for _ in range(M//20000):
    A = rng.normal(size=(20000, Np, Np))
    Qm, _r = np.linalg.qr(A)
    u1 = np.einsum('nij,j->ni', Qm, t1)[:, :r]; u2 = np.einsum('nij,j->ni', Qm, t2)[:, :r]
    s11 = (u1*u1).sum(1); s12 = (u1*u2).sum(1); s22 = (u2*u2).sum(1)
    acc += np.array([s11.mean(), s12.mean(), (s11**2).mean(), (s11*s22).mean(), (s12**2).mean(), (s11*s12).mean(), (s12*s22).mean()])
acc /= (M//20000)
A2 = alpha + 2*beta
pred = [r/Np*S11, r/Np*S12, A2*S11**2, alpha*S11*S22 + 2*beta*S12**2, (alpha + beta)*S12**2 + beta*S11*S22, A2*S11*S12, A2*S12*S22]
print("SM  MC  :", np.round(acc, 4)); print("SM  pred:", np.round(pred, 4))
# unit-vector moments E[(v1.n)^m1 (v2.n)^m2]
v1, v2 = rng.normal(size=Dp), rng.normal(size=Dp)
nvec = rng.normal(size=(2000000, Dp)); nvec /= np.linalg.norm(nvec, axis=1)[:, None]
x1, x2 = nvec@v1, nvec@v2
from math import comb, factorial
for (m1, m2) in [(2, 0), (1, 1), (2, 2), (3, 1), (4, 2), (3, 3)]:
    mc = (x1**m1*x2**m2).mean()
    tab = T.pt_table("Z", 6, "g11", "g12", "g22")
    line = [l for l in tab.split("\n") if l.startswith("Fill Z(%d,%d)" % (m1, m2))][0]
    rhs = line.split("=", 1)[1].rstrip(";").replace("^", "**")
    val = sp.sympify(rhs, locals={"rat": lambda a, b: a/b}).subs({ep: -2, sp.Symbol('g11'): v1@v1, sp.Symbol('g12'): v1@v2, sp.Symbol('g22'): v2@v2})
    print("PT(%d,%d)  MC %.5f  formula %.5f" % (m1, m2, mc, float(val)))
