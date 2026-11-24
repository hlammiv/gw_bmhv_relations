import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import moments, sympy as sp
# eta = 0 must reproduce the rank-3 table
ok = True
for (a, b, c), v in moments.table(3).items():
    vw = moments.moment_w(0, 0, a, b, c).subs({moments.eta: 0, moments.W2: 0})
    if sp.simplify(vw - v.subs(moments.r, 3)) != 0:
        ok = False; print('eta=0 mismatch', a, b, c)
print('eta=0 reduces to rank-3 table:', 'PASS' if ok else 'FAIL')
for row in moments.mc_check_w():
    print('MCw', row[0], 'MC=%.4f exact=%.4f' % (row[1], row[2]))
