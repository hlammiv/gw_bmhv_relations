# abelian Ward/ST identity at psibar(p)A(p)psi(0), eta^0, finite, LIM d->4: needed finite kinetic ct = A + B - F (kin 2)
import pickle, sympy as sp
xi, eta, ep, zs, zf, d1s = sp.symbols('xi eta ep zs zf d1s')
CT = {zs: -xi, d1s: -xi, zf: (5 + xi)/6}
D = '/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/'
S = pickle.load(open(D + 'res_se.pkl', 'rb')); V = pickle.load(open(D + 'res_v2.pkl', 'rb'))
def AB(P1, P2):
    u = 1 - eta; A = (P1 - P2/u)/3; B = (P2/u - A)/u
    f = lambda X: sp.expand(sp.series(sp.expand(X/sp.I), eta, 0, 1).removeO())
    return f(A), f(B)
names = sorted(set(k[:-3] for k in V))
for cn, col, sen in (('SW', 'C2C2', ['rainbow', 'crossed', 'ct_kin', 'ct_v1', 'ct_v2']), ('SW', 'C2S2', ['vp', 'ct_ph']), ('BM', 'C2S2', ['vp', 'ct_ph'])):
    sel = [n for n in names if n.startswith(cn + '_') and ((col == 'C2S2') == (('_vp' in n) or ('ct_ph' in n)))]
    A, B = AB(sum(V[n + '_V1'] for n in sel).subs(CT), sum(V[n + '_V2'] for n in sel).subs(CT))
    F = sp.expand(sum(S[cn + '_' + n] for n in sen).subs(CT)).coeff(eta, 0)
    d = sp.expand(A + B - F)
    print('%s %s: A+B-F poles %s %s ; finite %s' % (cn, col, sp.factor(d.coeff(ep, -2)), sp.factor(d.coeff(ep, -1)), sp.factor(d.coeff(ep, 0))))
print('2312.11291 S2_fct: kinetic ct = -(3xi^2+519xi+4558)/1440 Y^4 + (471xi^2-92xi+1221)/43200 TrY^2 Y^2  (same sign convention as A+B-F)')
print('worker/E11 (BM convention, violation): C2S2 -(471xi^2-92xi-16779)/43200')
