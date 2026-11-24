# sensitivity: drop the evanescent one-loop S2 counterterm -(1/3ep) khat^2 gbar (BM/SW (S2/3ep) Gbar dhat^2 Gbar)
import os, sys; os.environ['REFL7_NO_EVAN'] = '1'
sys.path.insert(0, '/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7')
import gen, sympy as sp
xi, eta, ep = sp.symbols('xi eta ep')
def p1(e):
    e = sp.expand(e); return sp.factor(e.coeff(eta, 1).coeff(ep, -1)), sp.factor(e.coeff(eta, 1).coeff(ep, -2))
g = [x for x in gen.se_graphs('5/6', 0) if x[0] == 'ct_ph'][0]
ct, _ = gen.compute_expr(gen.integrand(g, '', '5/6', 0), gen.PROJ['SE'], 1, 'sens_se')
import pickle
R = pickle.load(open('/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/res_se.pkl', 'rb'))
print('psibar psi C2S2 O(eta) poles (1/ep, 1/ep^2) without evanescent ct:', p1(R['BM_vp'] + ct))
ct, _ = gen.compute_expr(gen.rcpsi_graph('cp', 'ct', '5/6'), 'gi_(1)/4', 1, 'sens_rc')
R = pickle.load(open('/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/res_rc.pkl', 'rb'))
print('Rbar c(p)psi(0) CAS2 O(eta) poles without evanescent ct:', p1(-sp.Rational(1, 2)*(R['BM_cp_vp'] + ct)))
ct, _ = gen.compute_expr(gen.ghost_graph('ct', '5/6'), '1', 1, 'sens_gh')
G = pickle.load(open('/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/res_gh.pkl', 'rb'))
f = -sp.expand(G['BM_vp'] + ct)
print('ghost CAS2 O(eta) coefficient poles without evanescent ct (1/ep, 1/ep^2):', p1(f))
print('   ... its L-dependence cannot be seen at Q^2=1; worker sens.out claims non-local')
