"""refSC4: compare own Rbar c(p) psi(0) two-loop BMHV result with trackL7 res_R2BP.pkl and SC4 res_R2BP.pkl (data)."""
import os, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
mine = pickle.load(open(os.path.join(HERE, 'res_rcpsi_BM.pkl'), 'rb'))['total']
ep, xi, L, C2, CA, z3 = sp.symbols('ep xi L C2 CA z3')
loc = {x: sp.Symbol(x) for x in ('ep', 'xi', 'L', 'C2', 'CA', 'z2', 'z3')}
def S(x): return sp.sympify(str(x), locals=loc)
L7 = pickle.load(open(os.path.join(HERE, '..', 'trackL7', 'res_R2BP.pkl'), 'rb'))['two']
SC4 = pickle.load(open(os.path.join(HERE, '..', 'trackSC4', 'res_R2BP.pkl'), 'rb'))['two']
print('SC4 keys', list(SC4.keys()))
nd = 0
for j, kL7, kSC in ((0, 'S0', 'f0'), (1, 'S1', 'f1')):
    a = sp.expand(S(mine[j]))
    for name, other in (('trackL7', S(L7[kL7])), ('SC4', S(SC4.get(kSC, 0)))):
        d = sp.expand(a - sp.expand(other))
        d = sp.expand(sp.series(d, ep, 0, 1).removeO())
        nd += d != 0
        print('eta^%d vs %-8s: %s' % (j, name, 'IDENTICAL (poles, L, z3, ep^0)' if d == 0 else 'DIFF = %s' % sp.factor(d)))
print('differences:', nd)
