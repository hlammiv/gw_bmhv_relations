# restore L = ln(Q^2/mu^2) by dimensional analysis: an n-loop integral scales as (Q^2)^(-n ep).
# check: poles L-free at eta^0, absent at eta^1 (all L); print L-terms of finite O(eta) parts.
import pickle, sympy as sp
xi, eta, ep, zs, zf, d1s, z3, L = sp.symbols('xi eta ep zs zf d1s z3 L')
CT = {zs: -xi, d1s: -xi, zf: (5 + xi)/6}
D = '/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/'
def lw(name):  # loops of the integral
    return 1 if ('ct' in name) else 2
def scale(e, n):
    return sp.expand(e*sp.series(sp.exp(-n*ep*L), ep, 0, 3).removeO())
def AB(P1, P2):
    u = 1 - eta
    A = (P1 - P2/u)/3; B = (P2/u - A)/u
    tr = lambda X: sp.expand(sp.series(sp.expand(X/sp.I), eta, 0, 2).removeO())
    return tr(A), tr(B)
def rep(lbl, e):
    e = sp.expand(e); ok = True
    for k in (0, 1):
        c = e.coeff(eta, k)
        for j in (-2, -1):
            cj = sp.expand(c.coeff(ep, j))
            if cj.has(L): ok = False
            if k == 1 and cj != 0: ok = False
    print('  %-28s poles local & O(eta) pole-free: %s ; O(eta) finite L-part: %s' % (lbl, ok, sp.factor(sp.expand(e.coeff(eta, 1).coeff(ep, 0)).coeff(L, 1))))
    return ok
allok = True
R = pickle.load(open(D + 'res_se.pkl', 'rb'))
for cn, col, names in (('SW', 'C2C2', ['rainbow', 'crossed', 'ct_kin', 'ct_v1', 'ct_v2']), ('SW', 'C2S2', ['vp', 'ct_ph']), ('BM', 'C2S2', ['vp', 'ct_ph'])):
    allok &= rep('SE %s %s' % (cn, col), sum(scale(R[cn + '_' + n].subs(CT), lw(n)) for n in names))
for kin in (1, 2):
    R = pickle.load(open(D + 'res_v%d.pkl' % kin, 'rb'))
    names = sorted(set(k[:-3] for k in R))
    for cn, col in (('SW', 'C2C2'), ('SW', 'C2S2'), ('BM', 'C2S2')):
        sel = [n for n in names if n.startswith(cn + '_') and ((col == 'C2S2') == (('_vp' in n) or ('ct_ph' in n)))]
        P1 = sum(scale(R[n + '_V1'].subs(CT), lw(n)) for n in sel); P2 = sum(scale(R[n + '_V2'].subs(CT), lw(n)) for n in sel)
        A, B = AB(P1, P2)
        allok &= rep('V kin%d %s %s A' % (kin, cn, col), A); allok &= rep('V kin%d %s %s B' % (kin, cn, col), B)
G = pickle.load(open(D + 'res_gh.pkl', 'rb'))
for cn in ('SW', 'BM'):
    f = -(scale(G[cn + '_vp'], 2) + scale(G[cn + '_ct'], 1))
    f = sp.expand(f); X = f.coeff(eta, 0); Y = X + f.coeff(eta, 1)
    okX = not any(sp.expand(X.coeff(ep, j)).has(L) for j in (-2, -1)); okY = not any(sp.expand(Y.coeff(ep, j)).has(L) for j in (-2, -1))
    print('  ghost %s: X poles local %s, Y poles local %s; Y finite L-part %s' % (cn, okX, okY, sp.factor(sp.expand(Y.coeff(ep, 0)).coeff(L, 1))))
    allok &= okX and okY
R = pickle.load(open(D + 'res_rc.pkl', 'rb'))
for cn in ('SW', 'BM'):
    for kin in ('cp', 'psip'):
        r = -sp.Rational(1, 2)*(scale(R['%s_%s_vp' % (cn, kin)], 2) + scale(R['%s_%s_ct' % (cn, kin)], 1))
        allok &= rep('Rbar c psi %s %s' % (cn, kin), r)
print('ALL OK:', allok)
print('worker L-parts (O(eta) finite): SE C2S2 (7xi^2+6xi-53)/180; SE C2^2 -2xi^2/3; V1 C2S2 A1 (23xi^2+14xi-247)/270, B1 -(7xi^2+4xi-23)/54;')
print('  V2 C2S2 A1 (29xi^2+22xi+789)/2160, B1 -1/9; V1 C2^2 A1 -xi(xi-1)/3, B1 xi(3xi+1)/3; V2 C2^2 A1 -xi(8xi+1)/9, B1 -5xi/3;')
print('  ghost Y -(xi^2-1)L^2/144 + (7xi^2+8xi-31)L/288; Rc c(p)psi(0) (2xi+1)/216, c(0)psi(p) xi(2xi+1)/216')
