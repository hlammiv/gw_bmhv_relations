"""refL6: NDR check that Z1F/Z2 = Ztilde1/Ztilde3 has no C2 colours at two loops (general xi), and the implied
two-loop Ztilde1 (pure CA^2) from own vertex, quark and ghost self-energies."""
import os, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, xi, C2, CA = sp.symbols('ep xi C2 CA')
D = {t: pickle.load(open(os.path.join(HERE, 'res_%s.pkl' % t), 'rb')) for t in ('S1N', 'G1N', 'V2N', 'V1N')}
pole = lambda x: sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] < 0))
for V in ('V1N', 'V2N'):
    z1F = 1 - pole(D[V]['one']['A']) - pole(D[V]['two']['A'])          # a = 1 bookkeeping via orders
    a = sp.Symbol('a')
    Z1F = 1 - a * pole(D[V]['one']['A']) - a ** 2 * pole(D[V]['two']['A'])
    Z2 = 1 - a * pole(D['S1N']['one']['S']) - a ** 2 * pole(D['S1N']['two']['S'])
    Zt3 = 1 - a * pole(D['G1N']['one']['S']) - a ** 2 * pole(D['G1N']['two']['S'])
    r = sp.expand(sp.series(Z1F / Z2, a, 0, 3).removeO())
    r2 = sp.expand(r.coeff(a, 2))
    print(V, 'Z1F/Z2 one loop:', sp.factor(r.coeff(a, 1)))
    print(V, 'Z1F/Z2 two loops, C2^2 part:', sp.factor(r2.coeff(C2, 2)), ' C2 CA part:', sp.factor(r2.coeff(C2, 1).coeff(CA, 1)))
    zt1 = sp.expand(sp.series(r * Zt3, a, 0, 3).removeO())
    print(V, 'implied Ztilde1 = 1 +', sp.collect(sp.expand(zt1 - 1), [a, ep], sp.factor))
