import time, sympy as sp
from blob import triangle
from ref_engine import ser_expr, vadd, vscale, FLD
t=time.time()
K,Q=triangle()
print("K =", sp.collect(ser_expr(K,1,1),sp.Symbol('e')))
J=vadd(vscale(K,FLD(-3)),vscale(Q,FLD(-1)))
print("J =", sp.collect(ser_expr(J,1,1),sp.Symbol('e')))
print(time.time()-t)
