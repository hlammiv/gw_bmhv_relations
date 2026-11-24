"""Track L8: Forcer expansion-depth test.  The BMHV GG two-loop projections (incl. the lam^4 hat-hat part) computed
with msbarexpand=4 (res_GGBQ.pkl) and msbarexpand=5 (res_GGBQm5.pkl, two-loop graphs only) must agree through the
orders used by analysis.py (ep^1 for the two-loop graphs; the decomposition divides by d-5 only, never by ep)."""
import os, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep = sp.Symbol('ep')
a = pickle.load(open(os.path.join(HERE, 'res_GGBQ.pkl'), 'rb'))
b = pickle.load(open(os.path.join(HERE, 'res_GGBQm5.pkl'), 'rb'))
two_a = {}
for label, order, v in a['diag']:
    if order == 2 and not any(t in label for t in ('Gs', '3s', '4s', '4t', 'Fk', 'Fv')):
        for k, x in v.items():
            two_a[k] = sp.expand(two_a.get(k, 0) + x)
ok = True
for k in b['two']:
    for n in range(-2, 3):
        d = sp.expand(sp.expand(two_a[k]).coeff(ep, n) - sp.expand(b['two'][k]).coeff(ep, n))
        print('%s ep^%d: %s' % (k, n, 'equal' if d == 0 else 'DIFFERENT'))
        if n <= 1 and d != 0:
            ok = False
print('summary:', 'PASS' if ok else 'FAIL')
