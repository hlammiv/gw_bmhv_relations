"""Track J6: analysis of the SM fermion-sector breaking (a2_xy.pkl): H-covariance checks, kinetic and
vertex counterterms for the W, Z, photon and gluon directions, by loop boson and by evanescent scheme."""
import sys, pickle
sys.path.insert(0, '.')
import sympy as sp
import a2_sm as S
from a2_sm import gs, g, gp, xi, cg, cz, cs, TL, TR, TH, Z8, sw, cw, e, Q, T3

out = pickle.load(open('a2_xy.pkl', 'rb'))
GR = ['g', 'W', 'Z', 'A']
sm = lambda z: sp.factor(sp.simplify(z))
tw = sp.Symbol('t_w', positive=True)

def tot(X, k, a, groups=GR):
    M = Z8
    for gname in groups:
        M = M + out[(X, k, a, gname)]
    return M.applyfunc(sp.simplify)

T = {'L': TL, 'R': TR}
print('=== 1. H directions (photon a=A, gluon a=G1): x^a, y^a for arbitrary (c_gamma, c_Z, c_s, xi)')
for a, nm in ((11, 'A'), (0, 'G1')):
    for X in 'LR':
        print('  a=%s %s:  x == 0: %s   y == 0: %s' % (nm, X, tot(X, 'x', a) == Z8, tot(X, 'y', a) == Z8))

print('=== 2. kinetic counterterm 16pi^2 K_X = (2+xi)/3 That.That - (1-xi)/6 {T_X, That};  check [T_X^a, K_X] = x_X^a')
K = {}
for X in 'LR':
    k = Z8
    for b in range(12):
        k = k + (2 + xi) / 3 * TH[b] * TH[b] - (1 - xi) / 6 * (T[X][b] * TH[b] + TH[b] * T[X][b])
    K[X] = k.applyfunc(sp.simplify)
    ok = all((T[X][a] * K[X] - K[X] * T[X][a] - tot(X, 'x', a)).applyfunc(sp.simplify) == Z8 for a in (0, 8, 9, 10, 11))
    print('  %s: commutator identity for a in {G1,W1,W2,Z,A}: %s' % (X, ok))
    print('     K_%s diag (u,d,nu,e) =' % X, [sm(K[X][i, i]) for i in (0, 3, 6, 7)])
    offd = all(K[X][i, j] == 0 for i in range(8) for j in range(8) if i != j)
    print('     diagonal: %s ; [K,Q]=0: %s ; colour singlet: %s' % (offd, (K[X] * Q - Q * K[X]) == Z8,
          all((K[X] * TL[c] - TL[c] * K[X]).applyfunc(sp.simplify) == Z8 for c in range(8))))

# canonical choice: remove the symmetric part (K_R -> 0; K_L -> traceless on each doublet)
Kc = {'R': Z8, 'L': sp.zeros(8, 8)}
kq = sm((K['L'][0, 0] - K['L'][3, 3]) / 2)
kl = sm((K['L'][6, 6] - K['L'][7, 7]) / 2)
for c in range(3):
    Kc['L'][c, c] = kq; Kc['L'][3 + c, 3 + c] = -kq
Kc['L'][6, 6] = kl; Kc['L'][7, 7] = -kl
print('  canonical K_L = kq*(2 T3) on quarks, kl*(2 T3) on leptons, K_R = 0:')
print('     kq =', kq, '   kl =', kl)

def Gct(X, a, groups=GR, Kmat=None):
    Kmat = Kc if Kmat is None else Kmat
    return (Kmat[X] * T[X][a] + tot(X, 'y', a, groups)).applyfunc(sp.simplify)

print('=== 3. gauge-vertex counterterms 16pi^2 G_X^a = K_X T_X^a + y_X^a (canonical K)')
print('  photon:  G^A - K e Q == 0 :', all((Gct(X, 11) - Kc[X] * T[X][11]).applyfunc(sp.simplify) == Z8 for X in 'LR'))
print('  gluon :  G^G1 - K g_s t == 0 :', all((Gct(X, 0) - Kc[X] * T[X][0]).applyfunc(sp.simplify) == Z8 for X in 'LR'))

def Wplus(X, groups=GR):
    return ((Gct(X, 8, groups) + sp.I * Gct(X, 9, groups)) / sp.sqrt(2)).applyfunc(sp.simplify)

subs_tw = lambda z: sp.factor(sp.simplify(z.subs(gp, g * tw)))
SCHEMES = [('S0: all 4-dim (CFV)', {cg: 0, cz: 0, cs: 0}),
           ('S1: gluon D-dim (KSW (0,1))', {cg: 0, cz: 0, cs: 1}),
           ('S2: gluon + photon-only D-dim', {cg: 1, cz: 0, cs: 1}),
           ('S3: KSW c_QED=c_QCD=1 (Yhat=Y_R)', {cg: 1, cz: 1, cs: 1})]
tree = g / sp.sqrt(2)
print('  W+ vertex, ratio to the tree coupling g/sqrt2, units 1/16pi^2, by loop boson')
for X in 'LR':
    for (i, j, nm) in ((0, 3, 'ubar W+ d'), (6, 7, 'nubar W+ e')):
        if X == 'R' and i == 6:
            continue
        print('   %s_%s :' % (nm, X))
        for gname in GR:
            # K part attributed to the group through its That dependence is kept in 'K' line
            yv = ((out[(X, 'y', 8, gname)] + sp.I * out[(X, 'y', 9, gname)]) / sp.sqrt(2))[i, j] / tree
            print('      y[%s loop] = %s' % (gname, sm(yv)))
        kv = (Kc[X] * (TL[8] + sp.I * TL[9]) / sp.sqrt(2))[i, j] / tree if X == 'L' else 0
        print('      K part     = %s' % sm(kv))
        full = Wplus(X)[i, j] / tree
        for snm, sub in SCHEMES:
            print('      %-36s total = %s' % (snm, subs_tw(full.subs(sub))))
    # charge covariance of G^{W+}:  [Q, G^+] = + G^+
    Gp = Wplus(X)
    print('   [Q, G^+_%s] = G^+_%s : %s ; colour singlet: %s' % (X, X, (Q * Gp - Gp * Q - Gp).applyfunc(sp.simplify) == Z8,
          all((Gp * TL[c] - TL[c] * Gp).applyfunc(sp.simplify) == Z8 for c in range(8))))

print('  Z vertex 16pi^2 G_X^Z, diagonal entries (u,d,nu,e); tree (g/c_w)(T3 P_L - s_w^2 Q)')
for X in 'LR':
    GZ = Gct(X, 10)
    print('   [Q,G^Z_%s]=0: %s' % (X, (Q * GZ - GZ * Q).applyfunc(sp.simplify) == Z8))
    for snm, sub in SCHEMES:
        d = [subs_tw((GZ[i, i] * cw / g).subs(sub)) for i in (0, 3, 6, 7)]
        print('      %-36s %s : %s' % (snm, X, d))

print('=== 4. comparison with CFV 2205.10381 eq. (ctSMPeven), S0, xi=1 (fermionic part)')
s0 = {cg: 0, cz: 0, cs: 0, xi: 1}
GL = Wplus('L'); GRt = Wplus('R')
print('   ubar_L W+ d_L / tree  :', sp.expand(subs_tw((GL[0, 3] / tree).subs(s0))), '   CFV: g^2 (9 - t_w^2)/36 , no g_s^2 term')
print('   nubar_L W+ e_L / tree :', sp.expand(subs_tw((GL[6, 7] / tree).subs(s0))), '   CFV: g^2 (1 - t_w^2)/4')
print('   ubar_R W+ d_R / tree  :', sp.expand(subs_tw((GRt[0, 3] / tree).subs(s0))), '   CFV: + g^2 2 t_w^2/9 (sign as printed), no g_s^2 term')
GZL = Gct('L', 10); GZR = Gct('R', 10)
print('   Z_L (u,d,nu,e) *c_w/g :', [sp.expand(subs_tw((GZL[i, i] * cw / g).subs(s0))) for i in (0, 3, 6, 7)])
print('        CFV: g^2 (9-t^2)/72 (u,-d), g^2 (1-t^2)/8 (nu,-e)')
print('   Z_R (u,d,nu,e) *c_w/g :', [sp.expand(subs_tw((GZR[i, i] * cw / g).subs(s0))) for i in (0, 3, 6, 7)])
print('        CFV as printed: -g^2 t^2 (4/18) u, +g^2 t^2/18 d, +g^2 t^2/2 e   (overall sign relative to the L terms)')

print('=== 5. KSW 2611.00141 anchors (abelian / commuting parts), general xi')
u = lambda c: sp.expand((1 + c**2) * (5 + xi) / 6 + c * (1 - xi) / 3)
yg = ((out[('L', 'y', 8, 'g')] + sp.I * out[('L', 'y', 9, 'g')]) / sp.sqrt(2))[0, 3] / tree
print('   gluon loop in ubar_L W d_L: ', sp.expand(yg), ' ; -u(c_s) g_s^2 C_F with u = 1+c^2-(1-c)^2 (1-xi)/6:',
      sp.expand(yg + u(cs) * gs**2 * sp.Rational(4, 3)) == 0)
ygR = ((out[('R', 'y', 8, 'g')] + sp.I * out[('R', 'y', 9, 'g')]) / sp.sqrt(2))[0, 3] / tree
print('   gluon loop in ubar_R W d_R:  +u(c_s) g_s^2 C_F :', sp.expand(ygR - u(cs) * gs**2 * sp.Rational(4, 3)) == 0)

print('=== 6. negative control: a non-H-covariant evanescent coupling (That^Z = kappa*g*tau_1-like matrix)')
kap = sp.Symbol('kappa')
THbad = list(TH); THbad[10] = kap * TL[8]
S.TH = THbad
res = S.parse()
for X in 'LR':
    yA = S.evaluate(res[(X, 'q')], 11).applyfunc(sp.simplify)
    xA = S.evaluate(res[(X, 'p')], 11).applyfunc(sp.simplify)
    print('   photon direction %s: y^A == 0: %s , x^A == 0: %s ; y^A[u,d] = %s' % (X, yA == Z8, xA == Z8, sm(yA[0, 3])))

print('=== 7. effect of the photon-only evanescent coupling: (S2 - S1), in units e^2/16pi^2, ratio to tree')
S.TH = TH
ee, s_, c_ = sp.symbols('e s_w c_w', positive=True)
def in_e(z):
    z = sp.simplify(z.subs({g: ee / s_, gp: ee / c_}))
    z = sp.simplify(z.subs(c_, sp.sqrt(1 - s_**2)))
    return sp.factor(z)
s1 = {cg: 0, cz: 0, cs: 1}; s2 = {cg: 1, cz: 0, cs: 1}
for X, i, j, nm in (('L', 0, 3, 'ubar_L W+ d_L'), ('L', 6, 7, 'nubar_L W+ e_L'), ('R', 0, 3, 'ubar_R W+ d_R')):
    full = Wplus(X)[i, j] / tree
    print('   %-16s S2 - S1 = %s' % (nm, in_e(full.subs(s2) - full.subs(s1))))
for X in 'LR':
    GZ = Gct(X, 10)
    print('   Z_%s (u,d,nu,e) [units e^2 g/c_w]: S2 - S1 = %s' % (X, [in_e(((GZ[i, i] * cw / g).subs(s2) - (GZ[i, i] * cw / g).subs(s1))) for i in (0, 3, 6, 7)]))
print('   kinetic: kq(S2) = %s , kl(S2) = %s ; kq(S1) = %s' % (in_e(kq.subs(s2)), in_e(kl.subs(s2)), kq.subs(s1)))
print('   right-handed W ud, photon loop only, c_gamma = 1:',
      in_e((((out[('R', 'y', 8, 'A')] + sp.I * out[('R', 'y', 9, 'A')]) / sp.sqrt(2))[0, 3] / tree).subs(s2)),
      '  (= 2 Q_u Q_d e^2 = -4/9 e^2: minus the LEFT VRL artefact, a4_left.out)')
print('   gluon loop, c_s = 1: L %s , R %s  (= -+ 2 C_F g_s^2)' % (sp.expand(yg.subs(cs, 1)), sp.expand(ygR.subs(cs, 1))))
print('=== 8. number of independent non-symmetric fermionic counterterm structures (one family, xi generic)')
for snm, sub in SCHEMES:
    n = 0; lst = []
    if sp.simplify(kq.subs(sub)) != 0: n += 1; lst.append('K_q')
    if sp.simplify(kl.subs(sub)) != 0: n += 1; lst.append('K_l')
    for X in 'LR':
        Gp = Wplus(X).subs(sub)
        for (i, j, nm) in ((0, 3, 'W ud'), (6, 7, 'W nu e')):
            if sp.simplify(Gp[i, j]) != 0: n += 1; lst.append(nm + '_' + X)
        GZ = Gct(X, 10).subs(sub)
        for i, nm in ((0, 'Zu'), (3, 'Zd'), (6, 'Znu'), (7, 'Ze')):
            if sp.simplify(GZ[i, i]) != 0: n += 1; lst.append(nm + '_' + X)
    print('   %-36s %2d : %s' % (snm, n, ' '.join(lst)))

print('=== 9. full comparison with KSW 2611.00141 (their explicit SM coefficients dF_{qWq,L}, dF_{qWq,R}, dF_{lWl,L},')
print('       App. "Coefficients of Finite Symmetry-Restoring 1-Loop Counterterms"), family c_gamma = c_Z = c, general c, c_s, xi.')
print('       KSW keep the non-canonical K = dF_q, dF_l, so compare G = K_full T + y (K_full without its symmetric gluonic part); xi_F = 1 - xi.')
c = sp.Symbol('c')
fam = {cg: c, cz: c}
R_ = sp.Rational
xF = 1 - xi
uq = lambda cc: 1 + cc**2 - (1 - cc)**2 * xF / 6
YLq, Yu, Yd, YLl, Ye = R_(1, 6), R_(2, 3), R_(-1, 3), R_(-1, 2), R_(-1)
ksw = {
    ('L', 0, 3): -((6 - xF) / 6 * (gp**2 * YLq**2 + g**2 * R_(3, 4)) + uq(cs) * gs**2 * R_(4, 3)
                   + c * xF / 3 * gp**2 * (YLq * Yu + YLq * Yd + c / 2 * Yu * Yd)),
    ('L', 6, 7): -((6 - xF) / 6 * (gp**2 * YLl**2 + g**2 * R_(3, 4)) + c * xF / 3 * gp**2 * (YLl * Ye)),
    ('R', 0, 3): uq(c) * gp**2 * Yu * Yd + uq(cs) * gs**2 * R_(4, 3),
}
# KSW's dF_q contains only the hypercharge part; the gluonic part of K, c_s g_s^2 C_F (...), commutes with all
# generators (symmetric) and is dropped here as well
Kfull = {'L': K['L'].subs(cs, 0), 'R': K['R'].subs(cs, 0)}
allok = True
for (X, i, j), kv in ksw.items():
    ours = ((Gct(X, 8, Kmat=Kfull) + sp.I * Gct(X, 9, Kmat=Kfull)) / sp.sqrt(2))[i, j] / tree
    ours = sp.expand(sp.simplify(ours.subs(fam)))
    d = sp.factor(sp.simplify(sp.expand(kv) - ours))
    # expected: the only difference is -(5+xi)/6 g^2 C_2(G_L)/2 on the left-handed entries (BRST vs background field)
    exp = -(5 + xi) / 6 * g**2 if X == 'L' else 0
    ok = sp.simplify(d - exp) == 0
    allok = allok and ok
    print('   %s (%d,%d): KSW - ours = %s   [expected %s : %s]' % (X, i, j, d, 'C_A/2 term -(5+xi)/6 g^2' if X == 'L' else '0', ok))
    if X == 'R':
        # K_R T_R^W = 0 only if T_R^W = 0: confirm that the non-canonical K_R does not enter
        assert (K['R'] * TR[8]).applyfunc(sp.simplify) == Z8
kfam = [sm(Kfull['L'][i, i].subs(fam)) for i in (0, 3, 6, 7)]
kswK = [c * gp**2 * (-xF / 3 * yl * yr + c * (3 - xF) / 3 * yr**2) for yl, yr in ((YLq, Yu), (YLq, Yd), (YLl, 0), (YLl, Ye))]
okK = all(sp.simplify(a - b) == 0 for a, b in zip(kfam, kswK))
print('   kinetic K_L(u,d,nu,e) = KSW dF_q, dF_l : %s ; K_R T_R^W = 0' % okK)
print('   ALL KSW W-entry comparisons as expected:', allok and okK)
