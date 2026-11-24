"""Evaluate diagram term lists to sympy Laurent expansions (in eps, L, zeta, xi)."""
import sympy as sp
from algebra import evaluate
from reduce import average, to_series, integrate
from expand import expandV, xi, L, z2, z3, z4
import time

ep = sp.Symbol("ep")   # epsilon in final expressions


def compute(terms, bmhv, nloop, upto=0):
    acc = evaluate(terms)
    ser = average(acc) if bmhv else to_series(acc)
    res = integrate(ser, nloop)
    tot = 0
    for e, v in res.items():
        ex = expandV(v, nloop, upto)
        tot += (1 - xi) ** e * sum(c * ep ** p for p, c in ex.items())
    return sp.expand(tot)


def lau(expr, lo=-4, hi=0):
    expr = sp.expand(expr)
    return {p: sp.factor(expr.coeff(ep, p)) for p in range(lo, hi + 1) if expr.coeff(ep, p) != 0}


def show(name, expr, f=None):
    s = "%-34s" % name
    parts = []
    for p, c in sorted(lau(expr).items()):
        parts.append("ep^%d: %s" % (p, sp.collect(sp.expand(c), L)))
    line = s + " ; ".join(parts)
    print(line, flush=True)
    if f is not None:
        f.write(line + "\n")
