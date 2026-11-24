"""Referee M3: reading-point table from the blobs (blob.out, own) and kernels (kernel.py, own).
x(p) = sum_j c_j(e) (-p^2)^{-(j+1)e} I0(j);  L-coefficient = -sum_j (j+1) Res[c_j I0(j)]."""
import sympy as sp
e, xi = sp.symbols('e xi')
z3 = sp.zeta(3)
I0 = {1: (-sp.Rational(3, 4)/e - sp.Rational(7, 8) + e*(sp.pi**2/16 - sp.Rational(65, 16)), -1 - sp.Rational(5, 2)*e),
      2: (-sp.Rational(1, 2)/e - sp.Rational(1, 2) + e*(sp.pi**2/24 - 5), -1 - 3*e)}
one = {'3': 4 + 8*e, 'bose': (4 + 8*e)/3}
two = {'sym3': 16 + e*(100 - 48*z3), 'sym1': 0, 'sym2': 0,
       'out3': 4 + e*(42 - 48*z3) + (1 - xi)*4*e,
       'out1': -2 + e*(8*z3 - sp.Rational(29, 3)) - (1 - xi)*2*e}
two['out2'] = two['out1']
two['boseV'] = (two['sym3'] + two['sym1'] + two['sym2'])/3
two['boseO'] = (two['out3'] + two['out1'] + two['out2'])/3


def row(name, pieces):
    X = sum(c*I0[j][0] for c, j in pieces)
    Y = sum(c*I0[j][1] for c, j in pieces)
    X = sp.expand(sp.series(sp.expand(X), e, 0, 1).removeO())
    Y = sp.expand(sp.series(sp.expand(Y), e, 0, 1).removeO())
    L = -sum((j + 1)*sp.expand(c*I0[j][0]).coeff(e, -1) for c, j in pieces)
    print("%-36s pole %-8s L %-6s const %-28s y %s" % (name, sp.simplify(X.coeff(e, -1)), sp.simplify(L),
          sp.simplify(X.coeff(e, 0)), sp.simplify(Y.coeff(e, 0))))


row("external vertex", [(two['sym3'], 2)])
row("external vertex + Larin", [(two['sym3'], 2), (-4*one['3'], 1)])
row("Bose vertex", [(two['boseV'], 2)])
row("Bose vertex + Larin", [(two['boseV'], 2), (-4*one['bose'], 1)])
row("outside, leg 3", [(two['out3'], 2)])
row("outside, Bose", [(two['boseO'], 2)])
