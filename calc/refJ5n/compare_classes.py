"""compare own class sums with the worker's per-class sums (res3_*.pkl of calc/trackJ5n; data only)"""
import sys, os, pickle, glob
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sympy as sp
W = os.path.join(HERE, '..', 'trackJ5n')
ep, L, xi = sp.symbols('ep L xi'); CA, C2, S2 = sp.symbols('CA C2 S2')
def wsum(name):
    d = pickle.load(open(os.path.join(W, 'res3_%s.pkl' % name), 'rb'))
    tot = 0
    for lab, n, v in d:
        (k, e), = v.items()
        tot += e
    return sp.expand(tot)
def mine(s, groups):
    tot = 0
    for g in groups:
        f = os.path.join(HERE, 'res3_%s_%s.pkl' % (s, g))
        if not os.path.exists(f): return None
        tot += sum(pickle.load(open(f, 'rb')).values())
    return sp.expand(tot)
pairs = [('GGB_A', 'B', ['TA'], 'T'), ('GGN_A', 'N', ['TA'], 'T'), ('GGB_B', 'B', ['TB'], 'T'), ('GGN_B', 'N', ['TB'], 'T'),
         ('GGB_C', 'B', ['TC'], 'T'), ('GGN_C', 'N', ['TC'], 'T'), ('GGB_D', 'B', ['Db', 'Ds', 'Tb', 'Ts'], 'T'),
         ('GGN_D', 'N', ['Db', 'Ds', 'Tb', 'Ts'], 'T'), ('GGB_E', 'B', ['E'], 'T'), ('GGN_E', 'N', ['E'], 'T'),
         ('GGB_F', 'B', ['F'], 'T'), ('GGN_F', 'N', ['F'], 'T'), ('GB_A', 'B', ['GtA'], 'Gt'), ('GN_A', 'N', ['GtA'], 'Gt'),
         ('CGCB_A', 'B', ['VA'], 'V'), ('CGCN_A', 'N', ['VA'], 'V'), ('CGCB_B', 'B', ['VB'], 'V'), ('CGCN_B', 'N', ['VB'], 'V'),
         ('CGCB_D', 'B', ['Vb', 'Vs'], 'V'), ('CGCN_D', 'N', ['Vb', 'Vs'], 'V')]
for wn, s, gs, f in pairs:
    m = mine(s, gs)
    if m is None: continue
    w = wsum(wn)
    d = sp.simplify(m - w)
    if d == 0:
        print(wn, 'EQUAL'); continue
    # try normalisation factors
    for fac in (sp.I, -sp.I, -1, 2, sp.Rational(1, 2), 2 * sp.I, -2 * sp.I, sp.I / 2, -sp.I / 2):
        if sp.simplify(m * fac - w) == 0:
            print(wn, 'EQUAL up to worker normalisation factor', fac); break
    else:
        print(wn, 'DIFF; mine:', sp.collect(m, [L, ep])); print('      worker:', sp.collect(w, [L, ep]))
