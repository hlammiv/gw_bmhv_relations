# Referee J6: W-vertex / kinetic counterterm numbers from the DIRECT Ward-identity computation,
# compared with the worker's closed forms (table of Sec. 4 and a3_analyse.out).
import sympy as sp
from sympy import Rational as R, zeros, I
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import r2_sm as m

def canon(res, TL, TR, names):
    out = {}
    kapL = res[('L','W1')][4]   # dS (direct), K = -dS-type; worker: 16pi^2 K = -kappa ; dS = -kappa - Casimir-like
    return out

def numbers(g,gp,gs,cg,cZ,cs,xi):
    ok,res,(TL,TR,TH,f,names,par) = m.run(g,gp,gs,cg,cZ,cs,xi,verbose=False)
    assert ok
    out = {}
    # direct: K = +dS_direct mod symmetric (worker: K=-kappa, x=[kappa,T]; direct: [dS,T] = -x)
    dSL = res[('L','W1')][4]; dSR = res[('R','W1')][4]
    KL = dSL.applyfunc(sp.simplify); KR = dSR.applyfunc(sp.simplify)
    assert KL.is_diagonal() and KR.is_diagonal()
    ku,kd,kn,ke = KL[0,0],KL[3,3],KL[6,6],KL[7,7]
    kq = (ku-kd)/2; kl = (kn-ke)/2
    T3 = m.T3
    Kc = zeros(8,8)
    for i in range(3): Kc[i,i]=kq; Kc[3+i,3+i]=-kq
    Kc[6,6]=kl; Kc[7,7]=-kl
    # symmetric remainder must commute with all T_L; K_R must commute with all T_R
    for a in range(len(TL)):
        assert ((KL-Kc)*TL[a]-TL[a]*(KL-Kc)).applyfunc(sp.simplify)==zeros(8,8)
        assert (KR*TR[a]-TR[a]*KR).applyfunc(sp.simplify)==zeros(8,8)
    out['kq']=sp.simplify(kq); out['kl']=sp.simplify(kl)
    iW = names.index('W1'); iZ=names.index('Z'); iA=names.index('A'); iG=names.index('G1')
    GL = Kc*TL[iW] - res[('L','W1')][3]     # y = -Ydirect
    GR = - res[('R','W1')][3]
    out['udL'] = sp.simplify(GL[0,3]/(g/2)); out['nueL']=sp.simplify(GL[6,7]/(g/2)); out['udR']=sp.simplify(GR[0,3]/(g/2))
    GA = Kc*TL[iA] - res[('L','A')][3]
    out['GA-KeQ'] = (GA-Kc*TL[iA]).applyfunc(sp.simplify)==zeros(8,8) and res[('R','A')][3]==zeros(8,8)
    out['GG-Kt'] = res[('L','G1')][3]==zeros(8,8) and res[('R','G1')][3]==zeros(8,8)
    GZL = Kc*TL[iZ] - res[('L','Z')][3]; GZR = -res[('R','Z')][3]
    out['ZL'] = [sp.simplify(GZL[i,i]) for i in (0,3,6,7)]; out['ZR']=[sp.simplify(GZR[i,i]) for i in (0,3,6,7)]
    out['ZLdiag']=GZL.applyfunc(sp.simplify).is_diagonal(); 
    Q = m.Q
    for nm,G in (('W1L',GL),('W1R',GR)):
        # [Q,G^{W1}] = i G^{W2}-type: check charge structure: only (u,d),(d,u),(nu,e),(e,nu) entries, colour diagonal
        nz = [(i,j) for i in range(8) for j in range(8) if sp.simplify(G[i,j])!=0]
        out['cov_'+nm] = all(((i<3 and 3<=j<6 and j==i+3) or (j<3 and 3<=i<6 and i==j+3) or (i,j) in ((6,7),(7,6))) for i,j in nz)
    out['par']=par
    return out

pts = [(R(3),R(4),R(7,5),R(2,7)), (R(5),R(12),R(3,2),R(5,3)), (R(8),R(15),R(2),R(-3,4)), (R(3),R(4),R(1),R(1))]
for (g,gp,gs,xi) in pts:
    t2 = (gp/g)**2
    S0 = numbers(g,gp,gs,0,0,0,xi); S1 = numbers(g,gp,gs,0,0,1,xi); S2 = numbers(g,gp,gs,1,0,1,xi); S3 = numbers(g,gp,gs,1,1,1,xi)
    e2 = S1['par']['e']**2; sw2 = S1['par']['sw']**2; cw = S1['par']['cw']
    print("point g,gp,gs,xi =",g,gp,gs,xi)
    chk = lambda name,a,b: print("   %-46s %s   (direct %s, worker %s)"%(name, sp.simplify(a-b)==0, a, sp.nsimplify(b)))
    chk("S1 udL = (5+xi)/6 g^2(9-t^2)/36 - 8/3 gs^2", S1['udL'], (5+xi)/6*g**2*(9-t2)/36 - R(8,3)*gs**2)
    chk("S1 nueL = (5+xi)/6 g^2(1-t^2)/4", S1['nueL'], (5+xi)/6*g**2*(1-t2)/4)
    chk("S1 udR = -(5+xi)/27 g^2 t^2 + 8/3 gs^2", S1['udR'], -(5+xi)/27*g**2*t2 + R(8,3)*gs**2)
    chk("S0 udL: gs term (5+xi)/6*4/3", S0['udL'], (5+xi)/6*g**2*(9-t2)/36 - (5+xi)/6*R(4,3)*gs**2)
    chk("S0 udR", S0['udR'], -(5+xi)/27*g**2*t2 + (5+xi)/6*R(4,3)*gs**2)
    chk("S2-S1 udL = -(11xi+4)/54 e^2", S2['udL']-S1['udL'], -(11*xi+4)/54*e2)
    chk("S2-S1 nueL = -(xi+2)/6 e^2", S2['nueL']-S1['nueL'], -(xi+2)/6*e2)
    chk("S2-S1 udR = -(7-xi)/27 e^2", S2['udR']-S1['udR'], -(7-xi)/27*e2)
    chk("S2 kq = (1+2xi)/18 e^2", S2['kq'], (1+2*xi)/18*e2)
    chk("S2 kl = -(1+2xi)/6 e^2", S2['kl'], -(1+2*xi)/6*e2)
    chk("S1 kq = 0", S1['kq'], 0); chk("S1 kl = 0", S1['kl'], 0); chk("S0 kq = 0", S0['kq'], 0)
    t=sp.sqrt(t2)
    chk("S3 udL (worker a3 out)", S3['udL'], -(9*g**2*t2*xi+13*g**2*t2-3*g**2*xi-15*g**2+192*gs**2)/72)
    chk("S3 udR = -4(g^2 t^2 - 6 gs^2)/9", S3['udR'], -4*(g**2*t2-6*gs**2)/9)
    chk("S3 nueL", S3['nueL'], -g**2*(3*t2-1)*(xi+5)/24)
    gz = g/cw
    w = [-(8*sw2*xi+4*sw2-10*xi+25)/108, -(4*sw2*xi+2*sw2-5*xi-10)/108, -(2*xi+1)/R(12), (4*sw2*xi+2*sw2-3*xi+6)/12]
    for i,nm in enumerate('u d nu e'.split()):
        chk("S2-S1 Z_L[%s]"%nm, S2['ZL'][i]-S1['ZL'][i], w[i]*e2*gz)
    w = [-(xi-7)/27, (xi-7)/108, 0, (xi-7)/12]
    for i,nm in enumerate('u d nu e'.split()):
        chk("S2-S1 Z_R[%s]"%nm, S2['ZR'][i]-S1['ZR'][i], w[i]*e2*gz)
    for nm,S in (('S0',S0),('S1',S1),('S2',S2),('S3',S3)):
        print("   %s: photon y=0 (L,R): %s ; gluon y=0: %s ; Z diag: %s ; W charge/colour structure: %s %s ; kq,kl = %s , %s"%(nm,S['GA-KeQ'],S['GG-Kt'],S['ZLdiag'],S['cov_W1L'],S['cov_W1R'],S['kq'],S['kl']))
    # CFV S0 at xi: Z entries (times cw/g)
    print("   S0 Z_L*cw/g (u,d,nu,e):",[sp.nsimplify(z*cw/g) for z in S0['ZL']],"  Z_R*cw/g:",[sp.nsimplify(z*cw/g) for z in S0['ZR']])
    print("   S0 udL, nueL, udR:",S0['udL'],S0['nueL'],S0['udR'], "  [g^2(9-t^2)/36 =",g**2*(9-t2)/36,", gs^2*4/3 =",gs**2*R(4,3),", 2g^2t^2/9 =",2*g**2*t2/9,"]")
