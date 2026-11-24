"""Track L7: sensitivity of the O(eta) locality test.  With BM's evanescent one-loop S2 gluon counterterm
(S2/(3 ep)) Gbar dhat^2 Gbar switched off (run with L7_NO_CTE=1, files res_*x.pkl), the S2 fermion functions must
acquire non-local poles; this shows that the O(eta) test sees the evanescent one-loop counterterm."""
import os, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, L, C2, CA, S2 = sp.symbols('ep L C2 CA S2')
pole = lambda x: sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] < 0))
for t, keys in (('S1BS', ('S0', 'S1')), ('V2BS', ('A0', 'B0', 'A1', 'B1', 'C0')), ('R2BS', ('S0', 'S1')), ('G1BS', ('S0', 'S1'))):
    a = pickle.load(open(os.path.join(HERE, 'res_%s.pkl' % t), 'rb'))['two']
    b = pickle.load(open(os.path.join(HERE, 'res_%sx.pkl' % t), 'rb'))['two']
    for k in keys:
        d = sp.factor(pole(b[k] - a[k]))
        print('%s %s: pole(without ct_E) - pole(with) = %s ; L in poles without ct_E: %s' % (t, k, d, pole(b[k]).has(L)))
