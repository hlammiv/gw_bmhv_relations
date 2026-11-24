import pickle, sympy as sp
xi, eta, ep, z3 = sp.symbols('xi eta ep z3')
def show(lbl, e):
    e = sp.expand(e)
    for k in (0, 1):
        c = e.coeff(eta, k)
        print('  %s eta^%d: ' % (lbl, k), ' | '.join('ep^%d: %s' % (j, sp.factor(c.coeff(ep, j))) for j in (-2, -1, 0)))
G = pickle.load(open('/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/res_gh.pkl', 'rb'))
for cn in ('SW', 'BM'):
    f = -sp.expand(G[cn + '_vp'] + G[cn + '_ct'])
    X = f.coeff(eta, 0); Y = X + f.coeff(eta, 1)
    print('ghost C_A S2, %s finite gluon ct:' % cn)
    print('   X pole: ', sp.factor(X.coeff(ep, -2)), '/ep^2 +', sp.factor(X.coeff(ep, -1)), '/ep ; X finite', sp.factor(X.coeff(ep, 0)))
    print('   Y pole: ', sp.factor(Y.coeff(ep, -2)), '/ep^2 +', sp.factor(Y.coeff(ep, -1)), '/ep ; Y finite', sp.factor(Y.coeff(ep, 0)))
    for k in ('vp', 'ct'):
        e = -sp.expand(G[cn + '_' + k])
        print('     graph %s: eta^1 poles' % k, sp.factor(e.coeff(eta, 1).coeff(ep, -2)), sp.factor(e.coeff(eta, 1).coeff(ep, -1)))
print('worker: X = -1/(4ep^2) + (9xi^2+175)/(288ep); Y = (xi^2-1)[1/(144ep^2) + 17/(1728ep)]; Y finite(L=0) = -(311xi^2+1536xi-4727)/20736')
R = pickle.load(open('/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/res_rc.pkl', 'rb'))
for cn in ('SW', 'BM'):
    for kin in ('cp', 'psip'):
        r = -sp.Rational(1, 2)*sp.expand(R['%s_%s_vp' % (cn, kin)] + R['%s_%s_ct' % (cn, kin)])
        print('Rbar c psi C_A S2 %s kin %s:' % (cn, kin)); show('r', r)
        for k in ('vp', 'ct'):
            e = -sp.Rational(1, 2)*sp.expand(R['%s_%s_%s' % (cn, kin, k)])
            print('     graph %s: eta^1 poles' % k, sp.factor(e.coeff(eta, 1).coeff(ep, -2)), sp.factor(e.coeff(eta, 1).coeff(ep, -1)))
print('worker: pole CAS2 xi(9xi-1)/(144ep); finite eta^1 (L=0): c(p)psi(0) (39xi^2-43xi-32)/2592, c(0)psi(p) -xi(25xi+11)/2592')
