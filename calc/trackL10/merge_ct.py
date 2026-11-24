"""Track L10 (GG5 revision): merge the re-run counterterm class (runs RUN-c, L10_CLASSES=ct) with BM's finite GGG
coefficient c3 (BM 1/6) and the finite Tr_R[T^4] quartic coefficient c4 (BM 1) symbolic into res_RUN.pkl.
Check: at c3 = 1/6, c4 = 1 every re-run counterterm graph-projection equals the original one (same key set).
The first application (before the merge) printed ALL MATCH; re-applied, it is an idempotence check.
usage: python3 -I merge_ct.py bb bh hb hh hb2 bh2
"""
import os, sys, pickle
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
c3, c4 = sp.symbols('c3 c4')
ok_all = True
for run in sys.argv[1:]:
    fn = os.path.join(HERE, 'res_%s.pkl' % run)
    old = pickle.load(open(fn, 'rb'))
    new = pickle.load(open(os.path.join(HERE, 'res_%s-c.pkl' % run), 'rb'))
    oldct = {k: v for k, v in old.items() if k[1] == 'ct'}
    assert all(k[1] == 'ct' for k in new)
    keys = set(oldct) | set(new)
    bm = {c3: sp.Rational(1, 6), c4: 1}
    bad = [k for k in keys if sp.expand(sp.sympify(new.get(k, 0)).subs(bm) - sp.sympify(oldct.get(k, 0)).subs(bm)) != 0]
    n3 = sum(1 for v in new.values() if v.has(c3))
    n4 = sum(1 for v in new.values() if v.has(c4))
    print('%-4s ct graph-projections %d (old %d); depend on c3: %d, on c4: %d; mismatches at BM values: %d'
          % (run, len(new), len(oldct), n3, n4, len(bad)))
    if bad:
        ok_all = False
        continue
    if all(not v.has(c3) and not v.has(c4) for v in old.values()):
        merged = {k: v for k, v in old.items() if k[1] != 'ct'}
        merged.update(new)
        pickle.dump(merged, open(fn, 'wb'))
print('ALL MATCH' if ok_all else 'MISMATCH')
