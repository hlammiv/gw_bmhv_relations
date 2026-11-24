"""refSC4: compare SC4's hat table (calc/trackSC4/hattab.pkl, read as data) with this referee's hatcond.py."""
import os, sys, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import hatcond
HERE = os.path.dirname(os.path.abspath(__file__))
W = pickle.load(open(os.path.join(HERE, '..', 'trackSC4', 'hattab.pkl'), 'rb'))
m = sp.Symbol('m')
bad = 0
for key_, (o0, o1) in sorted(W.items()):
    a, b, c, e, f = key_
    T = hatcond.table(a, b, c, e, f)
    for kk in set(T) | set(o0) | set(o1):
        mine = T.get(kk, 0)
        if (e + f) % 2:
            print('odd', key_); continue
        mine = sp.expand(sp.series(sp.sympify(mine).subs(hatcond.d, m + 4) / hatcond.eta ** ((e + f) // 2), hatcond.eta, 0, 2).removeO())
        w0 = sp.sympify(o0.get(kk, '0'), locals={'m': m})
        w1 = sp.sympify(o1.get(kk, '0'), locals={'m': m})
        dif = sp.simplify(mine.coeff(hatcond.eta, 0) - w0) , sp.simplify(mine.coeff(hatcond.eta, 1) - w1)
        if dif != (0, 0):
            bad += 1
            print('DIFF', key_, kk, dif)
print('compared %d SC4 table entries (eta^0 and eta^1 coefficients of every G-monomial): %d differ' % (len(W), bad))
