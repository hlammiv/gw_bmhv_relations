"""Referee J6c: S2 antifield-vertex difference on W (worker: xi/6 (3 - s^2) g^2 quark, xi/2 c^2 g^2 lepton)."""
import sympy as sp
exec(open('r2_check.py').read().split("print('\\n=== (1)")[0])
B = bosons(1, 1, 0, (xi, xi, xi, xi))
res = assemble(B, 'conv')
for X in 'L':
    Om = res[X][2]['W1']
    print('S2 dOmega^W1_L / tree: ud', sp.factor(sp.simplify(Om[UD] / B['W1']['L'][UD])), '  nue', sp.factor(sp.simplify(Om[NE] / B['W1']['L'][NE])))
    print('KSW form would be xi/4 * 2 g^2 =', xi * g**2 / 2)
