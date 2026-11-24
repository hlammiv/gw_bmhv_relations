import sympy as sp
from blob import triangle
from vertex import outer, fit_traces
from ref_engine import ser_expr
print("trace fit (coefficients of kbar.p, kbar^2, (kbar.p)^2/p^2) x i:", fit_traces())
K,Q=triangle()
x,y=outer(K,1)
print("two-loop Y^2 TrY^3 vertex: x =", ser_expr(x,0,2), "  y =", ser_expr(y,0,2))
