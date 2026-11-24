"""Referee check 5: local part of four-photon function, V - B, zero momentum, IR mass m2 in denominators.
Also: IR-regulator independence is tested by using a different regulator (two massive + two massless
denominators combined:  1/((l^2)^2 (l^2-m2)^2) ) for the difference."""
import itertools, sympy as sp
from ref_engine import *
m2 = sp.Symbol('m2', positive=True)
lsl = sl(lvec)
def num(scheme, idx):
    tot = 0
    for perm in itertools.permutations(idx[1:]):
        gs = [G[idx[0]]] + [G[i] for i in perm]
        M = ONE
        for j, g in enumerate(gs):
            M = M*g*(PR if (scheme == 'B' or j == 0) else ONE)*lsl
        tot += -tr(M)
    return sp.expand(tot)
gb = lambda a, b: ETA[a] if a == b else 0
sym = lambda i: gb(i[0], i[1])*gb(i[2], i[3]) + gb(i[0], i[2])*gb(i[1], i[3]) + gb(i[0], i[3])*gb(i[1], i[2])
for idx in [(0,0,0,0), (2,2,2,2), (0,0,3,3), (1,2,1,2), (1,1,2,3)]:
    dN = sp.expand(num('V', idx) - num('B', idx))
    assert sp.expand(dN.subs(L[4], 0)) == 0          # difference vanishes at lhat = 0
    r1 = sp.simplify(laurent(integrate_poly(dN, 4, m2), sp.log(m2), 0))
    r2 = sp.simplify(laurent(integrate_poly(dN, 2, m2, n0=2), sp.log(m2), 0))
    print(idx, " V-B =", r1, " (other IR regulator:", r2, ")  (2/3) sym =", sp.Rational(2,3)*sym(idx))
    assert r1 == sp.Rational(2,3)*sym(idx) == r2
print("CONFIRMED: i(Gamma_V - Gamma_B)^{4 photon} = (2/3)(gg+gg+gg) e^4 Y^4 i/16pi^2, IR-regulator independent")
