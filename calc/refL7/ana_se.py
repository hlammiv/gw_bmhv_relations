import pickle, sympy as sp
xi, eta, ep, zs, zf, d1s, z3 = sp.symbols('xi eta ep zs zf d1s z3')
CT = {zs: -xi, d1s: -xi, zf: (5 + xi)/6}
R = pickle.load(open('/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/res_se.pkl', 'rb'))
def show(lbl, e):
    e = sp.expand(e.subs(CT))
    for k in (0, 1):
        c = e.coeff(eta, k)
        print('  %s eta^%d: ' % (lbl, k), ' | '.join('ep^%d: %s' % (j, sp.factor(c.coeff(ep, j))) for j in (-2, -1, 0)))
    return e
c22 = R['SW_rainbow'] + R['SW_crossed'] + R['SW_ct_kin'] + R['SW_ct_v1'] + R['SW_ct_v2']
print('psibar psi, C2^2 (abelian Y^4):'); e = show('sum', c22)
print('    SW 2312.11291 pole (= -ct):', -xi**2/2, '/ep^2 ;', sp.factor((5*xi**2 - xi - 18)/24), '/ep')
print('    per-graph eta^1 poles:', {k: sp.factor(sp.expand(R['SW_' + k].subs(CT)).coeff(eta, 1).coeff(ep, -1)) for k in ['rainbow', 'crossed', 'ct_kin', 'ct_v1', 'ct_v2']})
for cn in ('SW', 'BM'):
    s2 = R[cn + '_vp'] + R[cn + '_ct_ph']
    print('psibar psi, C2S2 (%s finite photon ct):' % cn); show('sum', s2)
print('    SW pole:', sp.factor((93*xi**2 - 16*xi - 157)/720), '/ep')
print('    worker finite eta^1 C2^2 (L=0):', sp.factor(-(360*xi**2*z3 - 311*xi**2 + 1296*xi*z3 + 265*xi - 1656*z3 + 1166)/sp.Integer(2520)))
print('    worker finite eta^1 C2S2 (L=0):', sp.factor(-(347*xi**2 + 281*xi - 4078)/sp.Integer(5400)))
