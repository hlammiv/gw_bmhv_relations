import pickle, sympy as sp
xi, eta, ep = sp.symbols('xi eta ep')
R = pickle.load(open('/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/res_one.pkl', 'rb'))
def ser(e, n=1):
    e = sp.expand(e); out = {}
    for k in (0, 1):
        c = e.coeff(eta, k)
        out[k] = sp.collect(sp.expand(c), ep, sp.factor)
    return out
def AB(P1, P2):
    u = 1 - eta
    A = (P1 - P2/u)/3; B = (P2/u - A)/u
    A = sp.series(sp.expand(A/sp.I), eta, 0, 2).removeO(); B = sp.series(sp.expand(B/sp.I), eta, 0, 2).removeO()
    return sp.expand(A), sp.expand(B)
print('SE F1:', ser(R['SE']))
for kin in (1, 2):
    A, B = AB(R['V%d_V1' % kin], R['V%d_V2' % kin])
    print('V kin%d A:' % kin, ser(A)); print('V kin%d B:' % kin, ser(B))
    if kin == 1:
        F = R['SE']
        print('  Ward kin1: A - F at eta^0, ep^0:', sp.factor(sp.expand(A - F).coeff(eta, 0).coeff(ep, 0)), ' (expect (5+xi)/6 = finite kinetic ct)')
        print('  pole A - F (eta^0):', sp.factor(sp.expand(A - F).coeff(eta, 0).coeff(ep, -1)))
print('VP g-contraction:', ser(R['VP_g']))
d = 4 - 2*ep; B0 = 1/ep + 2
pred = sp.series(-sp.Rational(1, 2)*B0/(d - 1)*((6*(d - 2) + 4*(4 - d))*(1 - eta) + 8*eta), ep, 0, 1).removeO()
print('   hand formula  :', ser(pred))
print('VP QQ-contraction:', ser(R['VP_QQ']))
predQ = sp.series(-sp.Rational(1, 2)*B0/(d - 1)*((4 - d)*(1 - eta)**2 + 2*eta*(1 - eta)), ep, 0, 1).removeO()
print('   hand formula  :', ser(predQ))
print('GH one loop (graph G; ratio -G):', ser(R['GH']))
for k in ('cp', 'psip'):
    print('RC', k, ser(R['RC_' + k]))
