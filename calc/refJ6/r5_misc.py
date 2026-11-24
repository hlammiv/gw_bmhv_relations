# Referee J6: (i) per-boson decomposition of the S2 charged-current entry (item 4 of the note),
# (ii) reference-theory artefact, (iii) LEFT-side Delta r from hand-derived structures, (iv) KSW hypercharge check in S3.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from sympy import Rational as R, zeros, I
import r2_sm as m
g,gp,gs = R(3),R(4),R(7,5)
for xi in (R(1),R(2,7)):
    TL,TR,TH,f,names,par = m.build(g,gp,gs,1,0,1)
    e2 = par['e']**2
    a = names.index('W1'); N=len(TL)
    def ypart(blist):
        y = zeros(8,8); DT = TR[a]-TL[a]
        for b in blist:
            W = TH[b]*TL[a]-TR[a]*TH[b]
            for c in range(N):
                if f[a,b,c]!=0: W += I*f[a,b,c]*TH[c]
            y += -(2+xi)/R(3)*TH[b]*W + (1-xi)/R(6)*TL[b]*W + (5+xi)/R(6)*TL[b]*DT*TL[b] + (1-xi)/R(6)*(TH[b]*DT*TH[b] + 2*TL[b]*DT*TH[b] + TH[b]*DT*TL[b])
        return sp.simplify(y[0,3]/(g/2))
    print("xi=%s: S2 udL photon-loop part %s  [claimed -(3xi-1)/9 e^2 = %s];  W-loop part minus its c_gamma=0 value %s [claimed (xi-1)/18 e^2 = %s]"%(
        xi, ypart([11]), -(3*xi-1)/9*e2, None, (xi-1)/18*e2))
    TL0,TR0,TH0,f0,_,_ = m.build(g,gp,gs,0,0,1)
    yW = ypart([8,9])
    TH_save = TH; 
    def ypart0(blist):
        y = zeros(8,8); DT = TR0[a]-TL0[a]
        for b in blist:
            y += (5+xi)/R(6)*TL0[b]*DT*TL0[b]
        return sp.simplify(y[0,3]/(g/2))
    print("       W-loop: S2 %s , S1 %s , difference %s"%(yW, ypart0([8,9]), sp.simplify(yW-ypart0([8,9]))))
    print("       -2 Q_u Q_d e^2 =", R(4,9)*e2, "; 2 Q_u Q_d e^2 =", -R(4,9)*e2)
# (iii) LEFT side
a_, tau, eps = sp.symbols('a tau epsilon')
Qu,Qd,Qe = R(2,3),R(-1,3),R(-1)
ndr = {'a1':(4,-8), 'b':(16,-12-8*a_), 'c2':(4,8*a_)}
hv  = {'a1':(4,0),  'b':(16,-2*tau),   'c2':(4,2*tau-4)}
ch = {'a1':Qu*Qd,'b':Qu*Qe,'c2':Qd*Qe}; sg={'a1':1,'b':-1,'c2':1}
pole = sum(ch[c]*sg[c]*ndr[c][0] for c in ch)/4 - (Qu**2+Qd**2+Qe**2)/2
dr = sp.expand(sum(ch[c]*sg[c]*(hv[c][1]-ndr[c][1]) for c in ch)/4)
print("LEFT: pole (vertices + Feynman-gauge wave functions) =",pole," ; Delta r =",dr," ; B_HV = B(a) - Delta r/4 =",sp.expand(a_/6-R(3,4)-dr/4))
print("      alternative (also restore the VLL normalisation of the same-line diagram, i.e. Larin-type for Q_u=Q_d): B =",sp.expand(a_/6-R(3,4)-(dr-2*Qu*Qd)/4))
