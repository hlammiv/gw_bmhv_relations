"""refL5: the d^{axy} part of the fermion triangle multiplies t1 + t2; check it integrates to zero (both schemes, kin 2)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, gen
from run_gluon import run, ser
ok = True
for scheme in ('N', 'B'):
    for kin in (1, 2):
        terms = [(l, t) for l, t in gen.vertex_terms(scheme, kin, 'naS2', tri_sign2='1') if l.startswith('na.tri')]
        r = run(terms, scheme, {'P1': '(1/4)*g_(1,mu)', 'P2': '(1/4)*(-1)*g_(1,p)*p(mu)'}, 'furry_%s%d' % (scheme, kin))
        v = [sp.simplify(x) for x in r.values()]
        print(scheme, kin, 't1+t2 projections:', v)
        ok &= all(x == 0 for x in v)
print('summary: Furry (d-part of triangle) vanishes:', 'PASS' if ok else 'FAIL')
