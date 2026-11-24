"""Validations: trace convention; one-loop triangle K, J at khat=0 vs Track M;
two-loop Y^2 TrY^3 vertex (one-loop triangle inserted, outer loop) vs Track H / Paper I."""
import sympy as sp
import triangle
from outer import outer, split_u
from bm import series_of, check_trace_convention
print("trace convention ok:", check_trace_convention())
Kv, Jv = triangle.compute()
us = sp.Symbol('u')
K = sp.expand(series_of(Kv, 1)); J = sp.expand(series_of(Jv, 1))
print("K(e,u) =", K, "  [Track M at u=0: 4/3 + 26/9 e]")
print("J(e,u) =", J, "  [Track M at u=0: singular c.t. row 4xi/3 = xi J/e -> J = 4e/3]")
x, y = outer(split_u(Kv), 1)
print("two-loop Y^2 TrY^3 vertex: x =", series_of(x, 0), " y =", series_of(y, 0),
      "  [Track H: x = -1/e - 7/2 + 2L, y = -4/3; Paper I pole -1/e]")
