"""refL5: remainders Delta_psiGpsi (S2 parts) in both kinematics from vertex_<kin>.pkl (independent FORM/Forcer)."""
import pickle, sympy as sp
ep, xi, L, z3 = sp.symbols('ep xi L z3')
def fin(x): return sp.expand(sp.series(sp.expand(x), ep, 0, 1).removeO().coeff(ep, 0))
def pol(x): return sp.expand(sp.expand(x) - sp.expand(sp.series(sp.expand(x), ep, 0, 1).removeO().coeff(ep, 0)))
target = {'C2S2': -(552*xi**2 + 471*xi + 17977) / sp.Integer(10800), 'CAS2': -(2019*xi**2 - 5363*xi + 28144) / sp.Integer(86400)}
allok = True
res = {}
for kin in (1, 2):
    col = pickle.load(open('vertex_%d.pkl' % kin, 'rb'))['col']
    for c2, c1 in (('C2S2', 'C2'), ('CAS2', 'CA')):
        for k, nm in ((0, 'A'), (1, 'B')):
            FN1 = col[('N', c1)][k]
            comp = fin(-sp.Rational(5, 6) * FN1 + sp.Rational(5, 6) * xi * sp.diff(FN1, xi))
            d = sp.expand(col[('B', c2)][k] - col[('N', c2)][k])
            rem = sp.factor(fin(d) - comp)
            pd = sp.factor(pol(col[('B', c2)][k]) - pol(col[('N', c2)][k]))
            print('kin%d %s %s: B-N finite = %s ; composition = %s ; remainder = %s ; pole(B)-pole(N) = %s' % (kin, c2, nm, sp.factor(fin(d)), comp, rem, pd))
            res[(kin, c2, nm)] = rem
            want = target[c2] if nm == 'A' else 0
            ok = sp.simplify(rem - want) == 0
            allok &= ok
            print('    equals L3 zero-momentum value:', ok)
    # pole equality between kinematics
for c in ('C2S2', 'CAS2'):
    for s in ('N', 'B'):
        p1 = pol(pickle.load(open('vertex_1.pkl', 'rb'))['col'][(s, c)][0]); p2 = pol(pickle.load(open('vertex_2.pkl', 'rb'))['col'][(s, c)][0])
        print('poles of A[%s] in %s equal in both kinematics:' % (c, s), sp.simplify(p1 - p2) == 0)
        allok &= sp.simplify(p1 - p2) == 0
print('summary: all checks', 'PASS' if allok else 'FAIL')
