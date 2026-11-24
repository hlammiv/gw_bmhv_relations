import sys, os, pickle
HERE = '/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7'; sys.path.insert(0, HERE)
import gen, sympy as sp
xi, eta, ep = sp.symbols('xi eta ep')
PR = {'P1': 'g_(1,mext)/4', 'P2': 'g_(1,pb)/4', 'P3': 'g_(1,pb)/4'}
res = {}
for kin in (1, 2):
    for P in ('P1', 'P2', 'P3'):
        r, mons = gen.compute_expr(gen.nonab_vertex(kin, P), PR[P], 1, 'nonab%d_%s' % (kin, P))
        res[(kin, P)] = r
pickle.dump(res, open(HERE + '/res_nonab.pkl', 'wb'))
R1 = pickle.load(open(HERE + '/res_one.pkl', 'rb'))
def tr(X, n=2): return sp.expand(sp.series(sp.expand(X), eta, 0, n).removeO())
for kin in (1, 2):
    P1, P2, P3 = [res[(kin, P)] for P in ('P1', 'P2', 'P3')]
    print('kin%d P3 eta^0 (must vanish):' % kin, sp.simplify(sp.expand(P3).coeff(eta, 0)))
    C = sp.expand(P3).coeff(eta, 1)            # O(eta^0) of C (graph units)
    P2p = tr(P2/(1 - eta)) - C*eta
    A = tr((P1 - P2p)/3); B = tr((P2p - A)/(1 - eta))
    A, B, C = [sp.expand(x/sp.I) for x in (A, B, C)]
    # calibrate: pole of non-abelian graph A (eta^0) must be 3(1+xi)/4 * CA  (Z_1F: C2 xi + CA(3+xi)/4, abelian-type graph gives (C2-CA/2) xi)
    pole = sp.factor(A.coeff(eta, 0).coeff(ep, -1))
    s = sp.factor(sp.Rational(3, 4)*(1 + xi)/pole)
    print('kin%d nonab A pole (graph units):' % kin, pole, ' -> normalization s =', s)
    # abelian-type graph (C2 coefficient), colour (C2 - CA/2): CA part = -1/2 * abelian
    Pa1, Pa2 = R1['V%d_V1' % kin], R1['V%d_V2' % kin]
    u = 1 - eta
    Aa = tr(((Pa1 - Pa2/u)/3)/sp.I); Ba = tr(((Pa2/u - (Pa1 - Pa2/u)/3)/u)/sp.I)
    for nm, X, Xa in (('A', A, Aa), ('B', B, Ba), ('C', C, 0)):
        tot = sp.expand(s*X - sp.Rational(1, 2)*Xa)
        print('  CA part %s: eta^0 %s | eta^1 %s' % (nm, sp.collect(sp.expand(tot.coeff(eta, 0)), ep, sp.factor), sp.collect(sp.expand(tot.coeff(eta, 1)), ep, sp.factor)))
print('worker one loop CA (L=0): kin1 A1 (11xi+13)/24 + ep(85xi+59)/72, B1 -(xi-1)/12 - ep 8(xi-1)/36, C0 -(5xi+7)/12 - ep(25xi+47)/36')
print('                          kin2 A1 (3xi^2-11xi-16)/48 + ep(27xi^2-139xi-32)/144, B1 (xi-1)(3xi+5)/48 + ep(xi-1)(27xi+43)/144, C0 (xi-1)(3xi+29)/24 + ep(xi-1)(27xi+329)/144')
