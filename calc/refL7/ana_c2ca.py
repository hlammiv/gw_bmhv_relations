import pickle, sympy as sp
xi, eta, ep, zs, zf, d1s, z3, L = sp.symbols('xi eta ep zs zf d1s z3 L')
D = '/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/'
R = pickle.load(open(D + 'res_c2ca.pkl', 'rb')); S = pickle.load(open(D + 'res_se.pkl', 'rb'))
sc = lambda e, n: sp.expand(e*sp.series(sp.exp(-n*ep*L), ep, 0, 3).removeO())
parts = {'crossed(-1/2)': sc(-S['SW_crossed']/2, 2), '3g': sc(R['3g'], 2), 'ym': sc(R['ym'], 2), 'ymct': sc(R['ymct'], 1),
         'vct': sc((S['SW_ct_v1'] + S['SW_ct_v2']).subs({d1s: -(3 + xi)/4, zs: 0, zf: 0}), 1)}
tot = sp.expand(sum(parts.values()))
for k in (0, 1):
    c = tot.coeff(eta, k)
    print('C2CA psibar psi eta^%d:' % k, ' | '.join('ep^%d: %s' % (j, sp.factor(c.coeff(ep, j))) for j in (-2, -1, 0)))
print('per-graph eta^1 1/ep poles:', {n: sp.factor(sp.expand(v).coeff(eta, 1).coeff(ep, -1).subs(L, 0)) for n, v in parts.items()})
print('worker C2CA: pole -xi(xi+3)/(4ep^2) - (3xi^2-36xi-181)/(72ep); eta^1 finite: -L(3xi^2+9xi-22)/36 + (360xi^2 z3+2307xi^2-2232xi z3+8140xi+1872z3-8067)/5040')
